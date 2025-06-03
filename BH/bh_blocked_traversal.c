#include "bh.h"
#include "bh_blocked_traversal.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"

#if defined(__SSE2__) || defined(__aarch64__)
  #include <simde/x86/avx2.h>
  #include <simde/x86/fma.h>
  #include <simde/x86/svml.h>
  #include <simde/arm/neon.h>
#else
  #warning SSE2/NEON support is not available. Code will not compile.
#endif

#define DEBUG 0
#define THETA2 0.25


void print_m256d(const char* name, simde__m256d vec) {
    double data[4];
    simde_mm256_storeu_pd(data, vec); // Store the vector data into an array

    printf("%s: [%.2f, %.2f, %.2f, %.2f]\n",
           name, data[0], data[1], data[2], data[3]);
}

#define BLOCK_SIZE 4    //should be multiple of 4 (or vector size of platform)

bool is_leaf(PolarNode *node) {
    return node->child[0] == NULL && node->child[1] == NULL && node->child[2] == NULL && node->child[3] == NULL &&
           node->child[4] == NULL && node->child[5] == NULL && node->child[6] == NULL && node->child[7] == NULL;
}

// linearize tree by traversing with DFS
int linearize_tree(PolarNode *node, double *x_array, double *y_array, double *z_array, double *m_array, int *index_array) {
    if (!node) return 0;

    if (is_leaf(node)){
        #if DEBUG
        printf("Leaf node found at (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
        #endif

        *x_array = node->com_xcomp;
        *y_array = node->com_ycomp;
        *z_array = node->com_zcomp;
        *m_array = node->mass;
        *index_array = node->body_index;
        return 1;
    }
    // internal node
    int count = 0;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            count += linearize_tree(node->child[i], x_array + count, y_array + count, z_array + count, m_array + count, index_array + count);
        }
    }
    return count;
}

simde__m256d distance2_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z){
    simde__m256d node_x = simde_mm256_set1_pd(node->com_xcomp);
    simde__m256d node_y = simde_mm256_set1_pd(node->com_ycomp);
    simde__m256d node_z = simde_mm256_set1_pd(node->com_zcomp);

    const simde__m256d dx = simde_mm256_sub_pd(node_x, x);
    const simde__m256d dy = simde_mm256_sub_pd(node_y, y);
    const simde__m256d dz = simde_mm256_sub_pd(node_z, z);

    simde__m256d r_sq_geom = simde_mm256_mul_pd(dx, dx);
    r_sq_geom = simde_mm256_fmadd_pd(dy, dy, r_sq_geom);
    r_sq_geom = simde_mm256_fmadd_pd(dz, dz, r_sq_geom);

    return r_sq_geom;
}

double node_size(PolarNode *n) {
    FLOP(1);
    double dr = n->r_max - n->r_min;

    FLOP(2);
    double dphi_arc = n->r_max * (n->p_max - n->p_min);

    double max_sin_phi_in_cell;
    FLOP(5);
    if (n->p_min <= PI / 2.0 && n->p_max >= PI / 2.0) {
        max_sin_phi_in_cell = 1.0;
    } else {
        max_sin_phi_in_cell = fmax(sin(n->p_min), sin(n->p_max));
    }

    FLOP(3);
    double dtheta_arc = n->r_max * max_sin_phi_in_cell * (n->t_max - n->t_min);

    FLOP(2);
    return fmax(dr, fmax(dphi_arc, dtheta_arc));
}

void polar_force_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z,
                                  simde__m256d particle_masses, simde__m256d mask,
                                  simde__m256d *f_r_accum, simde__m256d *f_phi_accum, simde__m256d *f_theta_accum) {

    double node_mass_scalar = node->mass;
    if (node_mass_scalar == 0.0) {
        return;
    }

    // Setup Constants 
    // Pre-multiply G * node_mass as scalars before broadcasting.
    const simde__m256d G_node_mass_vec = simde_mm256_set1_pd(G * node_mass_scalar);

    const simde__m256d node_pos_x = simde_mm256_set1_pd(node->com_xcomp);
    const simde__m256d node_pos_y = simde_mm256_set1_pd(node->com_ycomp);
    const simde__m256d node_pos_z = simde_mm256_set1_pd(node->com_zcomp);
    const simde__m256d one = simde_mm256_set1_pd(1.0);
    const simde__m256d eps = simde_mm256_set1_pd(1e-9);

    const simde__m256d dx = simde_mm256_sub_pd(node_pos_x, x);
    const simde__m256d dy = simde_mm256_sub_pd(node_pos_y, y);
    const simde__m256d dz = simde_mm256_sub_pd(node_pos_z, z);

    // Calculate squared distance
    simde__m256d r_sq_geom = simde_mm256_mul_pd(dx, dx);
    r_sq_geom = simde_mm256_fmadd_pd(dy, dy, r_sq_geom);
    r_sq_geom = simde_mm256_fmadd_pd(dz, dz, r_sq_geom);

    const simde__m256d r_sq_force = simde_mm256_add_pd(r_sq_geom, eps);
    const simde__m256d inv_r_force_sq = simde_mm256_div_pd(one, r_sq_force);
    const simde__m256d inv_r_force = simde_mm256_sqrt_pd(inv_r_force_sq);
    const simde__m256d inv_r_force_cubed = simde_mm256_mul_pd(inv_r_force, inv_r_force_sq);

    // Calculate the common force factor
    const simde__m256d common_force_factor = simde_mm256_mul_pd(G_node_mass_vec,
                                                                simde_mm256_mul_pd(particle_masses, inv_r_force_cubed));

    const simde__m256d force_x_cart = simde_mm256_mul_pd(common_force_factor, dx);
    const simde__m256d force_y_cart = simde_mm256_mul_pd(common_force_factor, dy);
    const simde__m256d force_z_cart = simde_mm256_mul_pd(common_force_factor, dz);

    // Spherical Coordinate Transformation 
    const simde__m256d r_xy_sq_angle = simde_mm256_fmadd_pd(y, y, simde_mm256_fmadd_pd(x, x, eps));
    const simde__m256d r1_sq_angle = simde_mm256_fmadd_pd(z, z, r_xy_sq_angle);

    const simde__m256d r_xy_angle = simde_mm256_sqrt_pd(r_xy_sq_angle);
    const simde__m256d r1_angle = simde_mm256_sqrt_pd(r1_sq_angle);

    const simde__m256d inv_r_xy_angle = simde_mm256_div_pd(one, r_xy_angle);
    const simde__m256d inv_r1_angle = simde_mm256_div_pd(one, r1_angle);

    // Calculate trigonometric components
    const simde__m256d cos_phi = simde_mm256_mul_pd(x, inv_r_xy_angle);
    const simde__m256d sin_phi = simde_mm256_mul_pd(y, inv_r_xy_angle);
    const simde__m256d cos_theta = simde_mm256_mul_pd(z, inv_r1_angle);
    const simde__m256d sin_theta = simde_mm256_mul_pd(r_xy_angle, inv_r1_angle);

    // Project Cartesian forces to Polar components using FMA
    const simde__m256d Fxy_proj = simde_mm256_fmadd_pd(force_y_cart, sin_phi,
                                                      simde_mm256_mul_pd(force_x_cart, cos_phi));

    const simde__m256d force_r = simde_mm256_fmadd_pd(Fxy_proj, sin_theta,
                                                     simde_mm256_mul_pd(force_z_cart, cos_theta));

    const simde__m256d force_phi = simde_mm256_fnmadd_pd(force_x_cart, sin_phi,
                                                        simde_mm256_mul_pd(force_y_cart, cos_phi));

    const simde__m256d force_theta = simde_mm256_fnmadd_pd(force_z_cart, sin_theta,
                                                           simde_mm256_mul_pd(Fxy_proj, cos_theta));

    // Accumulate Forces 
    *f_r_accum = simde_mm256_blendv_pd(*f_r_accum, simde_mm256_add_pd(*f_r_accum, force_r), mask);
    *f_phi_accum = simde_mm256_blendv_pd(*f_phi_accum, simde_mm256_add_pd(*f_phi_accum, force_phi), mask);
    *f_theta_accum = simde_mm256_blendv_pd(*f_theta_accum, simde_mm256_add_pd(*f_theta_accum, force_theta), mask);
}

void recurse(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z, simde__m256d m, simde__m256d mask, simde__m256d *f_x, simde__m256d *f_y, simde__m256d *f_z){

    if (!node) return;
    #if DEBUG
    printf("---------------------------\n");
    #endif

    simde__m256d distance2 = distance2_packed(node, x, y, z);

    simde__m256d size2 = simde_mm256_set1_pd(node_size(node)*node_size(node));


    simde__m256d theta2 = simde_mm256_set1_pd(THETA2);
    FLOP(4);
    theta2 = simde_mm256_mul_pd(theta2, distance2);

    FLOP(4);
    simde__m256d condition = simde_mm256_cmp_pd(size2, theta2, SIMDE_CMP_LT_OQ);

    int condition_mask = simde_mm256_movemask_pd(condition);

    #if DEBUG
    printf("Node: (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
    print_m256d("size", size);
    print_m256d("theta", theta);
    print_m256d("condition", condition);
    printf("simde_mm256_movemask_pd(condition): 0x%x\n", condition_mask);
    print_m256d("mask", mask);
    #endif

    // OR given mask and condition mask
    condition = simde_mm256_or_pd(mask, condition);
    #if DEBUG
    print_m256d("condition", condition);
    #endif

    // no need to traverse further
    if (condition_mask == 0xF || is_leaf(node)) {
        #if DEBUG
        printf("not traversing further\n");
        print_m256d("f_x", *f_x);
        #endif
        polar_force_packed(node, x, y, z, m, condition, f_x, f_y, f_z);
        #if DEBUG
        print_m256d("after: f_x", *f_x);
        #endif
        return;
    }
    // all points need to recurse further down, no need for polar_force_packed now
    if (condition_mask == 0) {
        #if DEBUG
        printf("recurse for all\n");
        #endif
        for (int i = 0; i < 8; ++i) {
            if (node->child[i]) {
                recurse(node->child[i], x, y, z, m, condition, f_x, f_y, f_z);
            }
        }
        return;
    }

    // some points should recurse, some end here
    // WORST CASE as we lose SIMD utilization
    #if DEBUG
    printf("recurse for some\n");
    print_m256d("f_x", *f_x);
    #endif
    polar_force_packed(node, x, y, z, m, condition, f_x, f_y, f_z);
    #if DEBUG
    print_m256d("after: f_x", *f_x);
    #endif
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            recurse(node->child[i], x, y, z, m, condition, f_x, f_y, f_z);
        }
    }
    return;

}


void traverse_packed(PolarNode *node, int start_body_idx, double *x_array, double *y_array, double *z_array, double *m_array, double *f_x, double *f_y, double *f_z){
    if (!node) return;

    simde__m256d x = simde_mm256_loadu_pd(&x_array[start_body_idx]);
    simde__m256d y = simde_mm256_loadu_pd(&y_array[start_body_idx]);
    simde__m256d z = simde_mm256_loadu_pd(&z_array[start_body_idx]);
    simde__m256d m = simde_mm256_loadu_pd(&m_array[start_body_idx]);

    simde__m256d f_x_vec = simde_mm256_loadu_pd(&f_x[start_body_idx]);
    simde__m256d f_y_vec = simde_mm256_loadu_pd(&f_y[start_body_idx]);
    simde__m256d f_z_vec = simde_mm256_loadu_pd(&f_z[start_body_idx]);

    simde__m256d empty_mask = simde_mm256_setzero_pd();

    recurse(node, x, y, z, m, empty_mask, &f_x_vec, &f_y_vec, &f_z_vec);

}


void calculate_forces_blocked_traversal(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {
    PolarNode *root = new_pnode();
    FLOP(2);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;

    // build the tree
    for (int i = 0; i < n_bodies; ++i) {
        #ifdef DEBUG
            // printf("Inserting body %d, x:%f, y:%f, z:%f\n", i, bodies[i].x, bodies[i].y, bodies[i].z);
        #endif
        polar_insert(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // linearize the tree
    double *x_array = malloc(sizeof(double) * n_bodies);
    double *y_array = malloc(sizeof(double) * n_bodies);
    double *z_array = malloc(sizeof(double) * n_bodies);
    double *m_array = malloc(sizeof(double) * n_bodies);
    int *index_array = malloc(sizeof(int) * n_bodies);

    int count = linearize_tree(root, x_array, y_array, z_array, m_array, index_array);

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
    }
    #endif

    // Temporary arrays for force calculation
    double *temp_fr = malloc(sizeof(double) * n_bodies);
    double *temp_fphi = malloc(sizeof(double) * n_bodies);
    double *temp_ftheta = malloc(sizeof(double) * n_bodies);

    // calculate forces using the tree
    for (int i = 0; i < count; i+=BLOCK_SIZE) {
        traverse_packed(root, i, x_array, y_array, z_array, m_array, temp_fr, temp_fphi, temp_ftheta);
    }

    #if DEBUG
    // print the temp arrays
    for (int i = 0; i < count; i++) {
        printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
        printf("temp_fr: %f, temp_fphi: %f, temp_ftheta: %f\n", temp_fr[i], temp_fphi[i], temp_ftheta[i]);
        printf("fr: %f, fphi: %f, ftheta: %f\n", fr[i], fphi[i], ftheta[i]);
    }
    #endif

    // Reorder forces back to original input order
    for (int i = 0; i < count; i++) {
        fr[index_array[i]] = temp_fr[i];
        fphi[index_array[i]] = temp_fphi[i];
        ftheta[index_array[i]] = temp_ftheta[i];
    }

    // Free all allocated memory
    free(x_array);
    free(y_array);
    free(z_array);
    free(m_array);
    free(index_array);
    free(temp_fr);
    free(temp_fphi);
    free(temp_ftheta);
    free_tree(root);
}


