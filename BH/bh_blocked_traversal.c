#include "bh.h"
#include "bh_blocked_traversal.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"

#if defined(__SSE2__) || defined(__aarch64__)
  #include <simde/x86/avx2.h>
  #include <simde/arm/neon.h>
#else
  #warning SSE2/NEON support is not available. Code will not compile.
#endif

#define DEBUG 0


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
int linearize_tree(PolarNode *node, double *x_array, double *y_array, double *z_array, double *m_array) {
    if (!node) return 0;

    if (is_leaf(node)){
        #ifdef DEBUG
        printf("Leaf node found at (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
        #endif

        *x_array = node->com_xcomp;
        *y_array = node->com_ycomp;
        *z_array = node->com_zcomp;
        *m_array = node->mass;
        return 1;
    }
    // internal node
    int count = 0;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            count += linearize_tree(node->child[i], x_array + count, y_array + count, z_array + count, m_array + count);
        }
    }
    return count;
}

simde__m256d distance_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z){
    simde__m256d node_x = simde_mm256_set1_pd(node->com_xcomp);
    simde__m256d node_y = simde_mm256_set1_pd(node->com_ycomp);
    simde__m256d node_z = simde_mm256_set1_pd(node->com_zcomp);

    simde__m256d dx = simde_mm256_sub_pd(x, node_x);
    simde__m256d dy = simde_mm256_sub_pd(y, node_y);
    simde__m256d dz = simde_mm256_sub_pd(z, node_z);
    simde__m256d r2 = simde_mm256_add_pd(simde_mm256_add_pd(simde_mm256_mul_pd(dx, dx), simde_mm256_mul_pd(dy, dy)), simde_mm256_mul_pd(dz, dz));

    return simde_mm256_sqrt_pd(r2);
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

void recurse(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z, simde__m256d m, int mask){

    simde__m256d distance = distance_packed(node, x, y, z);

    simde__m256d size = simde_mm256_set1_pd(node_size(node));


    simde__m256d theta = simde_mm256_set1_pd(THETA);
    theta = simde_mm256_mul_pd(theta, distance);

    simde__m256d condition = simde_mm256_cmp_pd(size, distance, SIMDE_CMP_LT_OQ);

}


void traverse_packed(PolarNode *node, int start_body_idx, double *x_array, double *y_array, double *z_array, double *m_array, double *f_x, double *f_y, double *f_z){
    if (!node) return;

    simde__m256d x = simde_mm256_loadu_pd(&x_array[start_body_idx]);
    simde__m256d y = simde_mm256_loadu_pd(&y_array[start_body_idx]);
    simde__m256d z = simde_mm256_loadu_pd(&z_array[start_body_idx]);
    simde__m256d m = simde_mm256_loadu_pd(&m_array[start_body_idx]);


    recurse(node, x, y, z, m, 0x1);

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
        polar_insert(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m);
    }

    // linearize the tree
    double *x_array = malloc(sizeof(double) * n_bodies);
    double *y_array = malloc(sizeof(double) * n_bodies);
    double *z_array = malloc(sizeof(double) * n_bodies);
    double *m_array = malloc(sizeof(double) * n_bodies);

    int count = linearize_tree(root, x_array, y_array, z_array, m_array);

    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f\n", i, x_array[i], y_array[i], z_array[i], m_array[i]);
    }

    // calculate forces using the tree
    for (int i = 0; i < n_bodies; i+=BLOCK_SIZE) {
        traverse_packed(root, i, x_array, y_array, z_array, m_array, fr, fphi, ftheta);
    }

    free_tree(root); // Free the tree after use
}
