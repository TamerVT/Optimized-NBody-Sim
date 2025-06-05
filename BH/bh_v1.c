#include "bh.h"
#include "bh_v1.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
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

#if DEBUG
static void print_m256d(const char* name, simde__m256d vec) {
    double data[4];
    simde_mm256_storeu_pd(data, vec); // Store the vector data into an array

    printf("%s: [%.2f, %.2f, %.2f, %.2f]\n",
           name, data[0], data[1], data[2], data[3]);
}
#endif

#define BLOCK_SIZE 4    //should be multiple of 4 (or vector size of platform)

static bool is_leaf(PolarNode *node) {
    return node->child[0] == NULL && node->child[1] == NULL && node->child[2] == NULL && node->child[3] == NULL &&
           node->child[4] == NULL && node->child[5] == NULL && node->child[6] == NULL && node->child[7] == NULL;
}

// linearize tree by traversing with DFS
static int linearize_tree(PolarNode *node, double *x_array, double *y_array, double *z_array, double *m_array, int *index_array) {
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

static simde__m256d distance2_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z){
    simde__m256d node_x = simde_mm256_set1_pd(node->com_xcomp);
    simde__m256d node_y = simde_mm256_set1_pd(node->com_ycomp);
    simde__m256d node_z = simde_mm256_set1_pd(node->com_zcomp);

    FLOP(3*4);
    const simde__m256d dx = simde_mm256_sub_pd(node_x, x);
    const simde__m256d dy = simde_mm256_sub_pd(node_y, y);
    const simde__m256d dz = simde_mm256_sub_pd(node_z, z);

    FLOP(4 * (1 + 4));
    simde__m256d r_sq_geom = simde_mm256_mul_pd(dx, dx);
    r_sq_geom = simde_mm256_fmadd_pd(dy, dy, r_sq_geom);
    r_sq_geom = simde_mm256_fmadd_pd(dz, dz, r_sq_geom);

    return r_sq_geom;
}

static double node_size(PolarNode *n) {
    FLOP(1);
    double dr = n->r_max - n->r_min;

    FLOP(2);
    double dphi_arc = n->r_max * (n->p_max - n->p_min);

    double max_sin_phi_in_cell;
    FLOP(2);
    if (n->p_min <= PI / 2.0 && n->p_max >= PI / 2.0) {
        max_sin_phi_in_cell = 1.0;
    } else {
        FLOP(2*30 + 1);
        max_sin_phi_in_cell = fmax(sin(n->p_min), sin(n->p_max));
    }

    FLOP(3);
    double dtheta_arc = n->r_max * max_sin_phi_in_cell * (n->t_max - n->t_min);

    FLOP(2);
    return fmax(dr, fmax(dphi_arc, dtheta_arc));
}

static void polar_force_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z,
                                simde__m256d m, simde__m256d mask,
                                simde__m256d *f_x, simde__m256d *f_y, simde__m256d *f_z) {
    // NOTE: This function calculates polar forces. The input pointers *f_x, *f_y, *f_z
    // are assumed to be accumulators for the polar components F_r, F_phi, and F_theta.

    double node_mass = node->mass;
    
    if (node_mass == 0.0) return;
    if (simde_mm256_movemask_pd(mask) == 0) return; // No particles to interact with

    double node_x = node->com_xcomp;
    double node_y = node->com_ycomp;
    double node_z = node->com_zcomp;

    simde__m256d distance = distance2_packed(node, x, y, z);
    // Add softening to prevent division by zero for close particles.
    FLOP(4*1);
    FLOP(4*12);
    distance = simde_mm256_add_pd(distance, simde_mm256_set1_pd(1e-18));
    distance = simde_mm256_sqrt_pd(distance);

    FLOP(4*1);
    simde__m256d inv_dist = simde_mm256_div_pd(simde_mm256_set1_pd(1.0), distance);

    // dx is the vector from node to particle (particle - node).
    FLOP(4*3);
    simde__m256d dx = simde_mm256_sub_pd(x, simde_mm256_set1_pd(node_x));
    simde__m256d dy = simde_mm256_sub_pd(y, simde_mm256_set1_pd(node_y));
    simde__m256d dz = simde_mm256_sub_pd(z, simde_mm256_set1_pd(node_z));

    //Gravitational Force Calculation
    FLOP(4*4);
    simde__m256d inv_dist_sq = simde_mm256_mul_pd(inv_dist, inv_dist);
    simde__m256d inv_dist_cubed = simde_mm256_mul_pd(inv_dist_sq, inv_dist);
    simde__m256d G_M_m = simde_mm256_mul_pd(m, simde_mm256_set1_pd(G * node_mass));
    simde__m256d scalar_factor = simde_mm256_mul_pd(G_M_m, inv_dist_cubed);

    // Cartesian force components: F_cartesian = S * (-dx, -dy, -dz)
    FLOP(4*6);
    simde__m256d Fx = simde_mm256_mul_pd(scalar_factor, simde_mm256_sub_pd(simde_mm256_setzero_pd(), dx));
    simde__m256d Fy = simde_mm256_mul_pd(scalar_factor, simde_mm256_sub_pd(simde_mm256_setzero_pd(), dy));
    simde__m256d Fz = simde_mm256_mul_pd(scalar_factor, simde_mm256_sub_pd(simde_mm256_setzero_pd(), dz));

    FLOP(4*5);
    simde__m256d r1_sq = simde_mm256_fmadd_pd(z, z, simde_mm256_fmadd_pd(y, y, simde_mm256_mul_pd(x, x)));
    // Soften r1 for acos and division, use r1_sq to preserve sign before sqrt for atan2
    FLOP(4*1 + 4*12);
    simde__m256d r1 = simde_mm256_sqrt_pd(simde_mm256_add_pd(r1_sq, simde_mm256_set1_pd(1e-20)));

    FLOP(4*40);
    simde__m256d phi1 = simde_mm256_atan2_pd(y, x);

    FLOP(4*3 + 4*40);
    simde__m256d z_div_r1 = simde_mm256_div_pd(z, r1);
    z_div_r1 = simde_mm256_max_pd(simde_mm256_set1_pd(-1.0), simde_mm256_min_pd(simde_mm256_set1_pd(1.0), z_div_r1));
    simde__m256d theta1 = simde_mm256_acos_pd(z_div_r1);

    FLOP(4*4*30);
    simde__m256d sin_t1 = simde_mm256_sin_pd(theta1);
    simde__m256d cos_t1 = simde_mm256_cos_pd(theta1);
    simde__m256d sin_p1 = simde_mm256_sin_pd(phi1);
    simde__m256d cos_p1 = simde_mm256_cos_pd(phi1);

    // Cartesian to Spherical Force Transformation
    // F_r     =  Fx*sin(t)cos(p) + Fy*sin(t)sin(p) + Fz*cos(t)
    // F_theta =  Fx*cos(t)cos(p) + Fy*cos(t)sin(p) - Fz*sin(t)
    // F_phi   = -Fx*sin(p) + Fy*cos(p)

    FLOP(4*3);
    simde__m256d Fx_cp_plus_Fy_sp = simde_mm256_add_pd(simde_mm256_mul_pd(Fx, cos_p1), simde_mm256_mul_pd(Fy, sin_p1));

    FLOP(4*11);
    simde__m256d Fr = simde_mm256_add_pd(simde_mm256_mul_pd(Fx_cp_plus_Fy_sp, sin_t1), simde_mm256_mul_pd(Fz, cos_t1));
    simde__m256d Ftheta = simde_mm256_add_pd(simde_mm256_mul_pd(Fx_cp_plus_Fy_sp, cos_t1), simde_mm256_mul_pd(Fz, simde_mm256_sub_pd(simde_mm256_setzero_pd(), sin_t1)));
    simde__m256d Fphi = simde_mm256_add_pd(simde_mm256_mul_pd(simde_mm256_sub_pd(simde_mm256_setzero_pd(), Fx), sin_p1), simde_mm256_mul_pd(Fy, cos_p1));

    // Add polar forces to the respective accumulators
    FLOP(4*3);
    simde__m256d f_r_new = simde_mm256_add_pd(*f_x, Fr);
    simde__m256d f_phi_new = simde_mm256_add_pd(*f_y, Fphi);
    simde__m256d f_theta_new = simde_mm256_add_pd(*f_z, Ftheta);

    // Update forces for active lanes
    *f_x = simde_mm256_blendv_pd(*f_x, f_r_new, mask);
    *f_y = simde_mm256_blendv_pd(*f_y, f_phi_new, mask);
    *f_z = simde_mm256_blendv_pd(*f_z, f_theta_new, mask);
}


static void recurse(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z, simde__m256d m, simde__m256d mask, simde__m256d *f_x, simde__m256d *f_y, simde__m256d *f_z){

    if (!node || simde_mm256_movemask_pd(mask) == 0x0) { // No node or no active particles
        return;
    }
    #if DEBUG
    printf("---------------------------\n");
    #endif

    simde__m256d distance2 = distance2_packed(node, x, y, z);

    double current_node_size = node_size(node);
    simde__m256d size2 = simde_mm256_set1_pd(current_node_size * current_node_size);

    FLOP(4);
    simde__m256d mac_threshold = simde_mm256_mul_pd(simde_mm256_set1_pd(THETA2), distance2);
    simde__m256d mac_satisfied_mask = simde_mm256_cmp_pd(size2, mac_threshold, SIMDE_CMP_LT_OQ);

    #if DEBUG
    printf("Node: (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
    print_m256d("size2", size2);
    print_m256d("theta", simde_mm256_set1_pd(THETA2));
    print_m256d("mac_satisfied_mask:", mac_satisfied_mask);
    print_m256d("mask", mask);
    #endif

    simde__m256d interact_with_this_node_mask;
    if (is_leaf(node)) {
        // If it's a leaf, all active particles interact with it, regardless of MAC
        interact_with_this_node_mask = mask;
    } else {
        // If internal node, interact only if MAC is satisfied for active particles
        interact_with_this_node_mask = simde_mm256_and_pd(mask, mac_satisfied_mask);
    }

    if (simde_mm256_movemask_pd(interact_with_this_node_mask) != 0x0) {
#if DEBUG
        printf("Interacting with current node.\n");
        print_m256d("interact_with_this_node_mask", interact_with_this_node_mask);
#endif
        polar_force_packed(node, x, y, z, m, interact_with_this_node_mask, f_x, f_y, f_z);
    }
    // Determine which particles need to recurse further
    if (!is_leaf(node)) {
        // Recurse if particle is active AND MAC was NOT satisfied
        // mask AND (NOT mac_satisfied_mask)
        simde__m256d recurse_to_children_mask = simde_mm256_andnot_pd(mac_satisfied_mask, mask);
        if (simde_mm256_movemask_pd(recurse_to_children_mask) != 0x0) {
#if DEBUG
            printf("Recursing to children.\n");
            print_m256d("recurse_to_children_mask", recurse_to_children_mask);
#endif
            for (int i = 0; i < 8; ++i) {
                if (node->child[i]) {
                    recurse(node->child[i], x, y, z, m, recurse_to_children_mask, f_x, f_y, f_z);
                }
            }
        }
    }
}


static void traverse_packed(PolarNode *node, int start_body_idx, int n_total_particles_linearized, double *x_array, double *y_array, double *z_array, double *m_array, double *f_x, double *f_y, double *f_z){
    if (!node) return;

    simde__m256d x = simde_mm256_loadu_pd(&x_array[start_body_idx]);
    simde__m256d y = simde_mm256_loadu_pd(&y_array[start_body_idx]);
    simde__m256d z = simde_mm256_loadu_pd(&z_array[start_body_idx]);
    simde__m256d m = simde_mm256_loadu_pd(&m_array[start_body_idx]);

    simde__m256d f_x_vec = simde_mm256_loadu_pd(&f_x[start_body_idx]);
    simde__m256d f_y_vec = simde_mm256_loadu_pd(&f_y[start_body_idx]);
    simde__m256d f_z_vec = simde_mm256_loadu_pd(&f_z[start_body_idx]);

    // Create initial_active_mask: marks which lanes in the current block correspond to actual particles
    uint64_t mask_elements_int[BLOCK_SIZE];
    int particles_in_this_block = n_total_particles_linearized - start_body_idx;
    for(int k=0; k < BLOCK_SIZE; ++k) {
        // Ensure we don't go past n_total_particles_linearized for the mask,
        // and also don't try to process more than BLOCK_SIZE lanes.
        mask_elements_int[k] = (k < particles_in_this_block && k < BLOCK_SIZE) ? UINT64_MAX : 0;
    }
    simde__m256d initial_active_mask = simde_mm256_castsi256_pd(simde_mm256_loadu_si256((simde__m256i*)mask_elements_int));

    recurse(node, x, y, z, m, initial_active_mask, &f_x_vec, &f_y_vec, &f_z_vec);

    // Store accumulated forces back to the arrays
    simde_mm256_storeu_pd(&f_x[start_body_idx], f_x_vec);
    simde_mm256_storeu_pd(&f_y[start_body_idx], f_y_vec);
    simde_mm256_storeu_pd(&f_z[start_body_idx], f_z_vec);
}


void calculate_forces_v1(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {
    PolarNode *root = new_pnode();
    FLOP(13);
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
    double *x_array = (double *)malloc(n_bodies * sizeof(double));
    double *y_array = (double *)malloc(n_bodies * sizeof(double));
    double *z_array = (double *)malloc(n_bodies * sizeof(double));
    double *m_array = (double *)malloc(n_bodies * sizeof(double));
    int *index_array = (int *)malloc(n_bodies * sizeof(int));

    int count = linearize_tree(root, x_array, y_array, z_array, m_array, index_array);

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
    }
    #endif

    // Temporary arrays for force calculation
    double *temp_fr = (double *)calloc(n_bodies, sizeof(double));
    double *temp_fphi = (double *)calloc(n_bodies, sizeof(double));
    double *temp_ftheta = (double *)calloc(n_bodies, sizeof(double));

    // calculate forces using the tree
    // we don't need to handle leftovers as it's handled by masking
    for (int i = 0; i < count; i+=BLOCK_SIZE) {
        traverse_packed(root, i, count,
                        x_array, y_array, z_array, m_array,
                        temp_fr, temp_fphi, temp_ftheta);
    }

    if (count > 0) {
        for (int i = 0; i < count; i++) {
            int original_idx = index_array[i];
            if (original_idx >= 0 && original_idx < n_bodies) { // Bounds check
                fr[original_idx] = temp_fr[i];
                fphi[original_idx] = temp_fphi[i];
                ftheta[original_idx] = temp_ftheta[i];
            } else {
                 fprintf(stderr, "Warning: Invalid original_idx %d from index_array[%d] during reordering.\n", original_idx, i);
            }
        }
    }


    #if DEBUG
    printf("Final forces (first 10, original order):\n");
    for (int i = 0; i < 10 && i < n_bodies; i++) {
        printf("Body %d: fr: %.10e, fphi: %.10e, ftheta: %.10e\n", i, fr[i], fphi[i], ftheta[i]);

    }
    #endif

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
