#include "bh.h"
#include "bh_v10.h"
#include "body.h"
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"
#include <string.h>

#if defined(__SSE2__) || defined(__aarch64__)
    #include <simde/x86/avx2.h>
    #include <simde/x86/fma.h>
    #include <simde/x86/svml.h>
    #include <simde/arm/neon.h>
#else
    #warning SSE2/NEON support is not available. Code will not compile.
#endif


typedef struct {
    char *memory;
    size_t total_size;
    size_t offset;
} Arena;


// typedef struct PolarNode_v8 {
//     double mass;
//     double com_xcomp, com_ycomp, com_zcomp;
//     double size_sq;
//     struct PolarNode_v8 *child[8];
//     uint32_t body_index; // 2^32 should be enoug bodies
//     uint8_t is_leaf; // 1 if leaf, 0 if internal node
//     double r_min, r_max;
//     // next cache line on Apple Silicon
//     double t_min, t_max;
//     double p_min, p_max;
// } PolarNode_v8; // << Use this name internally in bh_v6.c



/* node in polar Barnes–Hut tree */
typedef struct __attribute__((packed, aligned(32))) PolarNode_v10 {
    double com_xcomp, com_ycomp, com_zcomp;      /* centre-of-mass (Cartesian components)               */
    double mass;                                 /* total mass in this cell                             */
    double r_min; /* lower radial bound */
    double t_min; /* lower angular bound [rad] theta */
    double p_min; /* lower angular bound [rad] phi */
    double zero1;
    double r_max; /* upper radial bound */
    double t_max; /* upper angular bound [rad] theta */
    double p_max; /* upper angular bound [rad] phi */
    double zero2; /* such that we don't have to use masked stores */
    struct PolarNode_v10 *child[8];                  /* inner/outer × low/high angle x upper/lower angle    */
    bool is_internal;                            /* true if this node is not a leaf                          */
    double size_sq; /* squared size of the node*/
    uint32_t body_index;
} PolarNode_v10;

void free_tree_v10(PolarNode_v10 *node) {
    if (!node) return;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            free_tree_v10(node->child[i]);
        }
    }
    free(node);
}

#define INVALID_NODE_IDX UINT32_MAX

typedef struct __attribute__((aligned(32))) {
    double com_xcomp, com_ycomp, com_zcomp;
    double mass;
    double size_sq;
    uint32_t child_start;  // Index of first child in child array
    uint8_t child_count;   // Number of valid children
} LinearNode;

typedef struct {
    LinearNode *nodes;
    uint32_t *child_indices;
    uint32_t node_count;
    uint32_t child_array_size;
    uint32_t root_idx; // usually 0
} LinearizedTree;

#define DEBUG 0
#define THETA2 0.25

#define BLOCK_SIZE 4      //should be multiple of 4 (or vector size of platform)
#define PRECOMPUTE_UNROLL_FACTOR 2 // Unroll factor for precomputation of sin/cos values

#define LOAD_VECTORS(offset) \
    const simde__m256d x_##offset = simde_mm256_load_pd(&x_array[i + (offset)]); \
    const simde__m256d y_##offset = simde_mm256_load_pd(&y_array[i + (offset)]); \
    const simde__m256d z_##offset = simde_mm256_load_pd(&z_array[i + (offset)]);

#define COMPUTE_R_SQUARED(offset) \
    FLOP(8*3); \
    const simde__m256d r_xy_sq_angle_##offset = simde_mm256_fmadd_pd(y_##offset, y_##offset, simde_mm256_fmadd_pd(x_##offset, x_##offset, eps)); \
    const simde__m256d r1_sq_angle_##offset = simde_mm256_fmadd_pd(z_##offset, z_##offset, r_xy_sq_angle_##offset);

#define COMPUTE_SQRT(offset) \
    FLOP(2*4*12); \
    const simde__m256d r_xy_angle_##offset = simde_mm256_sqrt_pd(r_xy_sq_angle_##offset); \
    const simde__m256d r1_angle_##offset = simde_mm256_sqrt_pd(r1_sq_angle_##offset);

#define COMPUTE_INVERSE(offset) \
    FLOP(2*4*1); \
    const simde__m256d inv_r_xy_angle_##offset = simde_mm256_div_pd(one, r_xy_angle_##offset); \
    const simde__m256d inv_r1_angle_##offset = simde_mm256_div_pd(one, r1_angle_##offset);

#define COMPUTE_TRIG(offset) \
    FLOP(4*4*1); \
    const simde__m256d cos_phi_##offset = simde_mm256_mul_pd(x_##offset, inv_r_xy_angle_##offset); \
    const simde__m256d sin_phi_##offset = simde_mm256_mul_pd(y_##offset, inv_r_xy_angle_##offset); \
    const simde__m256d cos_theta_##offset = simde_mm256_mul_pd(z_##offset, inv_r1_angle_##offset); \
    const simde__m256d sin_theta_##offset = simde_mm256_mul_pd(r_xy_angle_##offset, inv_r1_angle_##offset);

#define STORE_RESULTS(offset) \
    simde_mm256_store_pd(&sin_phi_array[i + (offset)], sin_phi_##offset); \
    simde_mm256_store_pd(&cos_phi_array[i + (offset)], cos_phi_##offset); \
    simde_mm256_store_pd(&sin_theta_array[i + (offset)], sin_theta_##offset); \
    simde_mm256_store_pd(&cos_theta_array[i + (offset)], cos_theta_##offset);

#if PRECOMPUTE_UNROLL_FACTOR == 4
    #define UNROLL_LIST \
        X(0) \
        X(4) \
        X(8) \
        X(12)
#elif PRECOMPUTE_UNROLL_FACTOR == 8
    #define UNROLL_LIST \
        X(0) \
        X(4) \
        X(8) \
        X(12) \
        X(16) \
        X(20) \
        X(24) \
        X(28)
#elif PRECOMPUTE_UNROLL_FACTOR == 2
    #define UNROLL_LIST \
        X(0) \
        X(4)
#else
    #define UNROLL_LIST \
        X(0)
#endif


// total nodes
static uint32_t count_nodes(PolarNode_v10 *node) {
    if (!node) return 0;

    uint32_t count = 1; // Count this node
    if (!node->is_internal) {
        return count; // Leaf node, return count 1
    }
    for (int i = 0; i < 8; i++) {
        if (!node->child[i]){
            continue;
        }
        count += count_nodes(node->child[i]);
    }
    return count;
}

// total children (for children index array)
static uint32_t count_total_children(struct PolarNode_v10 *node) {
    if (!node) return 0;

    uint32_t total_children = 0;
    if (!node->is_internal) {
        return 0; // Leaf node has no children
    }
    for (int i = 0; i < 8; i++) {
        if (node->child[i]) {
            total_children += 1 + count_total_children(node->child[i]);
        }
    }
    return total_children;
}

static void free_linearized_tree(LinearizedTree *tree) {
    if (tree) {
        if (tree->nodes) {
            free(tree->nodes);
            tree->nodes = NULL;
        }
        if (tree->child_indices) {
            free(tree->child_indices);
            tree->child_indices = NULL;
        }
    }
}

// convert final tree to linearized structure using BFS
static uint32_t linearize_tree_bfs(PolarNode_v10 *root, LinearizedTree *linear_tree) {
    if (!root) return INVALID_NODE_IDX;

    uint32_t total_nodes = count_nodes(root);
    uint32_t total_children = count_total_children(root);

    linear_tree->nodes = aligned_alloc(32, total_nodes * sizeof(LinearNode));
    linear_tree->child_indices = malloc(total_children * sizeof(uint32_t));
    linear_tree->node_count = total_nodes;
    linear_tree->child_array_size = total_children;

    if (!linear_tree->nodes || (total_children > 0 && !linear_tree->child_indices)) {
        fprintf(stderr, "Failed to allocate linearized tree memory\n");
        free_linearized_tree(linear_tree);
        return INVALID_NODE_IDX;
    }

    typedef struct { PolarNode_v10 *orig; uint32_t linear_idx; } QueueEntry;
    QueueEntry *queue = malloc(total_nodes * sizeof(QueueEntry));
    uint32_t queue_head = 0, queue_tail = 0;
    uint32_t next_node_idx = 0;
    uint32_t next_child_idx = 0;

    queue[queue_tail++] = (QueueEntry){root, next_node_idx++};
    linear_tree->root_idx = 0;

    while (queue_head < queue_tail) {
        QueueEntry current = queue[queue_head++];
        PolarNode_v10 *orig_node = current.orig;
        uint32_t linear_idx = current.linear_idx;
        LinearNode *lin_node = &linear_tree->nodes[linear_idx];

        lin_node->com_xcomp = orig_node->com_xcomp;
        lin_node->com_ycomp = orig_node->com_ycomp;
        lin_node->com_zcomp = orig_node->com_zcomp;
        lin_node->mass = orig_node->mass;
        lin_node->size_sq = orig_node->size_sq;

        if (!orig_node->is_internal) {
            lin_node->child_start = INVALID_NODE_IDX; // Leaf node has no children
            lin_node->child_count = 0;
            continue;
        }
        uint8_t child_count = 0;
        for (int i = 0; i < 8; i++) {
            if (orig_node->child[i]) child_count++;
        }

        lin_node->child_count = child_count;

        if (child_count > 0) {
            lin_node->child_start = next_child_idx;

            // Add children to queue and child array
            for (int i = 0; i < 8; i++) {
                if (orig_node->child[i]) {
                    uint32_t child_linear_idx = next_node_idx++;
                    linear_tree->child_indices[next_child_idx++] = child_linear_idx;
                    queue[queue_tail++] = (QueueEntry){orig_node->child[i], child_linear_idx};
                }
            }
        } else {
            lin_node->child_start = INVALID_NODE_IDX;
        }
    }

    free(queue);
    return linear_tree->root_idx;
}

static void polar_force_packed_linearized(const LinearNode *node,
                                         simde__m256d x, simde__m256d y, simde__m256d z,
                                         simde__m256d particle_masses, simde__m256d mask,
                                         simde__m256d *f_r_accum, simde__m256d *f_phi_accum, simde__m256d *f_theta_accum,
                                         simde__m256d sin_phi, simde__m256d cos_phi,
                                         simde__m256d sin_theta, simde__m256d cos_theta) {

    double node_mass_scalar = node->mass;
    FLOP(1);
    if (node_mass_scalar == 0.0) return;

    FLOP(1);
    const simde__m256d G_node_mass_vec = simde_mm256_set1_pd(G * node_mass_scalar);

    const simde__m256d node_pos_x = simde_mm256_set1_pd(node->com_xcomp);
    const simde__m256d node_pos_y = simde_mm256_set1_pd(node->com_ycomp);
    const simde__m256d node_pos_z = simde_mm256_set1_pd(node->com_zcomp);
    const simde__m256d one = simde_mm256_set1_pd(1.0);
    const simde__m256d eps = simde_mm256_set1_pd(1e-9);

    FLOP(3*4);
    const simde__m256d dx = simde_mm256_sub_pd(node_pos_x, x);
    const simde__m256d dy = simde_mm256_sub_pd(node_pos_y, y);
    const simde__m256d dz = simde_mm256_sub_pd(node_pos_z, z);

    FLOP(4 + 2*8);
    simde__m256d r_sq_geom = simde_mm256_mul_pd(dx, dx);
    r_sq_geom = simde_mm256_fmadd_pd(dy, dy, r_sq_geom);
    r_sq_geom = simde_mm256_fmadd_pd(dz, dz, r_sq_geom);

    FLOP(4 + 4 + 4*12 + 4);
    const simde__m256d r_sq_force = simde_mm256_add_pd(r_sq_geom, eps);
    const simde__m256d inv_r_force_sq = simde_mm256_div_pd(one, r_sq_force);
    const simde__m256d inv_r_force = simde_mm256_sqrt_pd(inv_r_force_sq);
    const simde__m256d inv_r_force_cubed = simde_mm256_mul_pd(inv_r_force, inv_r_force_sq);

    FLOP(2*4);
    const simde__m256d common_force_factor = simde_mm256_mul_pd(G_node_mass_vec,
                                                                simde_mm256_mul_pd(particle_masses, inv_r_force_cubed));
    FLOP(3*4);
    const simde__m256d force_x_cart = simde_mm256_mul_pd(common_force_factor, dx);
    const simde__m256d force_y_cart = simde_mm256_mul_pd(common_force_factor, dy);
    const simde__m256d force_z_cart = simde_mm256_mul_pd(common_force_factor, dz);

    FLOP(4* (4+8) );
    const simde__m256d Fxy_proj = simde_mm256_fmadd_pd(force_y_cart, sin_phi,
                                                       simde_mm256_mul_pd(force_x_cart, cos_phi));
    const simde__m256d force_r = simde_mm256_fmadd_pd(Fxy_proj, sin_theta,
                                                      simde_mm256_mul_pd(force_z_cart, cos_theta));
    const simde__m256d force_phi = simde_mm256_fnmadd_pd(force_x_cart, sin_phi,
                                                         simde_mm256_mul_pd(force_y_cart, cos_phi));
    const simde__m256d force_theta = simde_mm256_fnmadd_pd(force_z_cart, sin_theta,
                                                          simde_mm256_mul_pd(Fxy_proj, cos_theta));

    FLOP(3*4);
    *f_r_accum = simde_mm256_blendv_pd(*f_r_accum, simde_mm256_add_pd(*f_r_accum, force_r), mask);
    *f_phi_accum = simde_mm256_blendv_pd(*f_phi_accum, simde_mm256_add_pd(*f_phi_accum, force_phi), mask);
    *f_theta_accum = simde_mm256_blendv_pd(*f_theta_accum, simde_mm256_add_pd(*f_theta_accum, force_theta), mask);
}

// Optimized recursive traversal using linearized tree
static void recurse_linearized(const LinearizedTree *tree, uint32_t node_idx,
                              simde__m256d x, simde__m256d y, simde__m256d z,
                              simde__m256d m, simde__m256d mask,
                              simde__m256d *f_x, simde__m256d *f_y, simde__m256d *f_z,
                              simde__m256d sin_phi, simde__m256d cos_phi,
                              simde__m256d sin_theta, simde__m256d cos_theta) {

    if (node_idx == INVALID_NODE_IDX || simde_mm256_movemask_pd(mask) == 0x0) {
        return;
    }

    const LinearNode *node = &tree->nodes[node_idx];

    // Fast MAC test using precomputed squared size
    FLOP(3*4);
    simde__m256d dx = simde_mm256_sub_pd(simde_mm256_set1_pd(node->com_xcomp), x);
    simde__m256d dy = simde_mm256_sub_pd(simde_mm256_set1_pd(node->com_ycomp), y);
    simde__m256d dz = simde_mm256_sub_pd(simde_mm256_set1_pd(node->com_zcomp), z);

    FLOP(4+8+8);
    simde__m256d distance2 = simde_mm256_fmadd_pd(dx, dx,
                             simde_mm256_fmadd_pd(dy, dy,
                             simde_mm256_mul_pd(dz, dz)));

    simde__m256d size2 = simde_mm256_set1_pd(node->size_sq);
    FLOP(4);
    simde__m256d mac_threshold = simde_mm256_mul_pd(simde_mm256_set1_pd(THETA2), distance2);
    FLOP(4);
    simde__m256d mac_satisfied = simde_mm256_cmp_pd(size2, mac_threshold, SIMDE_CMP_LT_OQ);

    simde__m256d interact_mask = !node->child_count ? mask :
                                simde_mm256_and_pd(mask, mac_satisfied);

    if (simde_mm256_movemask_pd(interact_mask) != 0x0) {
        polar_force_packed_linearized(node, x, y, z, m, interact_mask,
                                     f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
    }

    if (node->child_count) {
        simde__m256d recurse_mask = simde_mm256_andnot_pd(mac_satisfied, mask);
        if (simde_mm256_movemask_pd(recurse_mask) != 0x0) {

            // prefetch children nodes
            uint32_t child_start = node->child_start;
            for (uint8_t i = 0; i < node->child_count; i++) {
                uint32_t child_idx = tree->child_indices[child_start + i];
                __builtin_prefetch(&tree->nodes[child_idx], 0, 3);
            }

            for (uint8_t i = 0; i < node->child_count; i++) {
                uint32_t child_idx = tree->child_indices[child_start + i];
                recurse_linearized(tree, child_idx, x, y, z, m, recurse_mask,
                                 f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
            }
        }
    }
}

// Traversal function using linearized tree
static void traverse_packed_linearized(const LinearizedTree *tree, int start_body_idx, int n_total_particles_linearized,
                                      double *x_array, double *y_array, double *z_array, double *m_array,
                                      double *f_x, double *f_y, double *f_z,
                                      double *sin_phi_array, double *cos_phi_array,
                                      double *sin_theta_array, double *cos_theta_array) {
    if (!tree || !tree->nodes) return;

    simde__m256d x = simde_mm256_load_pd(&x_array[start_body_idx]);
    simde__m256d y = simde_mm256_load_pd(&y_array[start_body_idx]);
    simde__m256d z = simde_mm256_load_pd(&z_array[start_body_idx]);
    simde__m256d m = simde_mm256_load_pd(&m_array[start_body_idx]);

    simde__m256d f_x_vec = simde_mm256_load_pd(&f_x[start_body_idx]);
    simde__m256d f_y_vec = simde_mm256_load_pd(&f_y[start_body_idx]);
    simde__m256d f_z_vec = simde_mm256_load_pd(&f_z[start_body_idx]);

    // Load pre-calculated trigonometric values
    simde__m256d sin_phi_vec = simde_mm256_load_pd(&sin_phi_array[start_body_idx]);
    simde__m256d cos_phi_vec = simde_mm256_load_pd(&cos_phi_array[start_body_idx]);
    simde__m256d sin_theta_vec = simde_mm256_load_pd(&sin_theta_array[start_body_idx]);
    simde__m256d cos_theta_vec = simde_mm256_load_pd(&cos_theta_array[start_body_idx]);

    // Create initial_active_mask: marks which lanes in the current block correspond to actual particles
    uint64_t mask_elements_int[BLOCK_SIZE];
    int particles_in_this_block = n_total_particles_linearized - start_body_idx;
    for(int k = 0; k < BLOCK_SIZE; ++k) {
        mask_elements_int[k] = (k < particles_in_this_block && k < BLOCK_SIZE) ? UINT64_MAX : 0;
    }
    simde__m256d initial_active_mask = simde_mm256_castsi256_pd(simde_mm256_load_si256((simde__m256i*)mask_elements_int));

    recurse_linearized(tree, tree->root_idx, x, y, z, m, initial_active_mask,
                      &f_x_vec, &f_y_vec, &f_z_vec,
                      sin_phi_vec, cos_phi_vec, sin_theta_vec, cos_theta_vec);

    // Store accumulated forces back to the arrays
    simde_mm256_store_pd(&f_x[start_body_idx], f_x_vec);
    simde_mm256_store_pd(&f_y[start_body_idx], f_y_vec);
    simde_mm256_store_pd(&f_z[start_body_idx], f_z_vec);
}

// PolarNode_v8 *new_pnode_v6(void)
// {
//     return (PolarNode_v8 *)calloc(1, sizeof(PolarNode_v8));
// }

static void* aligned_calloc(size_t alignment, size_t size) {
    void* ptr = aligned_alloc(alignment, size);
    if (ptr) {
        memset(ptr, 0, size);
    }
    return ptr;
}

// static int quadrant_polar(const PolarNode_v8 *n, double xcomp, double ycomp, double zcomp) {
//     // only addition and multiplications
//     FLOP(2 + 2 + 1 + 1);
//     FLOP(12);
//     double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp) + 1e-9;
//     FLOP(40);
//     double theta = atan2(ycomp, xcomp);
//     FLOP(1 + 40);
//     double phi = acos(zcomp/r);
//     FLOP(1);
//     if (theta < 0) theta += 2*PI;

//     FLOP(3*2);
//     double r_mid = 0.5*(n->r_min + n->r_max);
//     double t_mid = 0.5*(n->t_min + n->t_max);
//     double p_mid = 0.5*(n->p_min + n->p_max);

//     FLOP(3);
//     int ri = (r >= r_mid);
//     int ti = (theta >= t_mid);
//     int pi = (phi >= p_mid);
//     return ri*4 + ti*2 + pi;
// }

// static void quad_polar_bbox(const PolarNode_v8 *n, int q,
//                             double *rmin, double *rmax,
//                             double *tmin, double *tmax,
//                             double *pmin, double *pmax)
// {
//     FLOP(6);
//     double r_mid = 0.5*(n->r_min + n->r_max);
//     double t_mid = 0.5*(n->t_min + n->t_max);
//     double p_mid = 0.5*(n->p_min + n->p_max);

//     if (q < 4) { *rmin = n->r_min; *rmax = r_mid; }
//     else       { *rmin = r_mid;    *rmax = n->r_max; }

//     if (q % 4 < 2) { *tmin = n->t_min; *tmax = t_mid; }
//     else            { *tmin = t_mid;    *tmax = n->t_max; }

//     if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
//     else            { *pmin = p_mid;    *pmax = n->p_max; }
// }

static inline bool is_leaf(PolarNode_v10 *node) {
    return !node->is_internal;
}


static double compute_node_actual_size_from_bounds(double r_min_node, double r_max_node,
                                                   double p_min_node, double p_max_node,
                                                   double t_min_node, double t_max_node) {
    FLOP(1);
    double dr = r_max_node - r_min_node;

    FLOP(2);
    double dphi_arc = r_max_node * (p_max_node - p_min_node);

    double max_sin_phi_in_cell;
    FLOP(1+1);
    if (p_min_node <= PI / 2.0 && p_max_node >= PI / 2.0) {
        max_sin_phi_in_cell = 1.0;
    } else {
        FLOP(30+30+1);
        max_sin_phi_in_cell = fmax(sin(p_min_node), sin(p_max_node));
    }

    FLOP(3);
    double dtheta_arc = r_max_node * max_sin_phi_in_cell * (t_max_node - t_min_node);

    FLOP(2);
    return fmax(dr, fmax(dphi_arc, dtheta_arc));
}


// static void polar_insert_v6(PolarNode_v8 *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
// {
//     FLOP(1);
//     if (root->mass == 0.0) {                       /* empty cell → store body      */
//         root->mass = m;
//         root->com_xcomp = xcomp;
//         root->com_ycomp = ycomp;
//         root->com_zcomp = zcomp;
//         root->body_index = body_idx;
//         root->is_internal = 0;
//         return;
//     }

//     if (is_leaf(root)) {                  /* first subdivision of this leaf node */
//         // Current 'root' is a leaf holding a particle. Move this particle to a new child.
//         int old_body_index = root->body_index;
//         double old_com_x = root->com_xcomp;
//         double old_com_y = root->com_ycomp;
//         double old_com_z = root->com_zcomp;
//         double old_mass = root->mass;

//         root->body_index = -1; // 'root' is now an internal node
//         root->is_internal = 1; // Mark as internal node

//         int oldq = quadrant_polar(root, old_com_x, old_com_y, old_com_z);
//         double rmin_old, rmax_old, tmin_old, tmax_old, pmin_old, pmax_old;
//         quad_polar_bbox(root, oldq, &rmin_old, &rmax_old, &tmin_old, &tmax_old, &pmin_old, &pmax_old);

//         PolarNode_v8 *c_old = new_pnode_v6();
//         c_old->r_min = rmin_old; c_old->r_max = rmax_old;
//         c_old->t_min = tmin_old; c_old->t_max = tmax_old;
//         c_old->p_min = pmin_old; c_old->p_max = pmax_old;
//         double actual_size_c_old = compute_node_actual_size_from_bounds(c_old->r_min, c_old->r_max, c_old->p_min, c_old->p_max, c_old->t_min, c_old->t_max);
//         c_old->size_sq = actual_size_c_old * actual_size_c_old; FLOP(1); // Squaring
//         root->child[oldq] = c_old;

//         polar_insert_v6(c_old, old_com_x, old_com_y, old_com_z, old_mass, old_body_index);
//     }

//     // 'root' is now treated as an internal node. Insert the new particle.
//     int q_new = quadrant_polar(root, xcomp, ycomp, zcomp);
//     if (root->child[q_new] == NULL) {
//         double rmin_new, rmax_new, tmin_new, tmax_new, pmin_new, pmax_new;
//         quad_polar_bbox(root, q_new, &rmin_new, &rmax_new, &tmin_new, &tmax_new, &pmin_new, &pmax_new);

//         PolarNode_v8 *c_new = new_pnode_v6();
//         c_new->r_min = rmin_new; c_new->r_max = rmax_new;
//         c_new->t_min = tmin_new; c_new->t_max = tmax_new;
//         c_new->p_min = pmin_new; c_new->p_max = pmax_new;
//         c_new->is_internal = 0; // Mark as leaf node
//         double actual_size_c_new = compute_node_actual_size_from_bounds(c_new->r_min, c_new->r_max, c_new->p_min, c_new->p_max, c_new->t_min, c_new->t_max);
//         c_new->size_sq = actual_size_c_new * actual_size_c_new; FLOP(1); // Squaring
//         root->child[q_new] = c_new;
//     }
//     polar_insert_v6(root->child[q_new], xcomp, ycomp, zcomp, m, body_idx);

//     FLOP(1);
//     double M = root->mass + m;
//     FLOP(3*4);
//     root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
//     root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
//     root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
//     root->mass = M;
//     root->body_index = body_idx;
// }

PolarNode_v10 *new_pnode_v10(void)
{
    char* p;
    p = aligned_calloc(32, sizeof(PolarNode_v10));
    return (PolarNode_v10 *)p;
}

void polar_insert_vectorized(PolarNode_v10 *root,  double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    FLOP(0);

    double result[4];
    simde__m256d min = simde_mm256_load_pd(&root->r_min);
    simde__m256d max = simde_mm256_load_pd(&root->r_max);
    simde__m256d added = simde_mm256_add_pd(min, max);
    simde__m256d mid = simde_mm256_mul_pd(added, simde_mm256_set1_pd(0.5));
    simde_mm256_storeu_pd(result, mid);
    if (!root->is_internal) {                  /* first subdivision            */
        // simde__m256d coords = _mm256_load_pd(root);
        // simde__m256d r2 = _mm256_mul_pd(coords, coords);
        // simde__m256d shuffled = _mm256_permute4x64_pd(r2, _MM_SHUFFLE(3, 0, 1, 2));
        // simde__m256d hadd = _mm256_hadd_pd(r2, shuffled);

        double r = sqrt(root->com_xcomp*root->com_xcomp + root->com_ycomp*root->com_ycomp + root->com_zcomp*root->com_zcomp);
        double theta = atan2(root->com_ycomp, root->com_xcomp);
        double phi = acos(root->com_zcomp/r);

        simde__m256d rthetaphi = simde_mm256_set_pd(0.0, phi, theta, r);

        

        PolarNode_v10 *c = new_pnode_v10();
        simde__m256d cmp_res = simde_mm256_cmp_pd(rthetaphi, mid, SIMDE_CMP_LT_OQ);

        simde__m256d new_mins = simde_mm256_blendv_pd(mid, min, cmp_res);
        simde__m256d new_maxs = simde_mm256_blendv_pd(max, mid, cmp_res);
        simde_mm256_store_pd(&c->r_min, new_mins);
        simde_mm256_store_pd(&c->r_max, new_maxs);


        
        c->com_xcomp = root->com_xcomp;
        c->com_ycomp = root->com_ycomp;
        c->com_zcomp = root->com_zcomp;
        c->mass = root->mass;
        c->body_index = root->body_index;
        double actual_size_c_old = compute_node_actual_size_from_bounds(c->r_min, c->r_max, c->p_min, c->p_max, c->t_min, c->t_max);
        c->size_sq = actual_size_c_old * actual_size_c_old; FLOP(1); // Squaring

        int oldq = 0;

    

        if (r >= result[0]) { oldq += 4; }

        if (theta >= result[1]) { oldq += 2; }

        if (phi >= result[2]) { oldq += 1; }

        root->child[oldq] = c;
        root->is_internal = true;
        root->body_index = -1; 
    }

    // int q = quadrant_polar(root, body->x, body->y, body->z);
    double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp);
    double theta = atan2(ycomp, xcomp);
    double phi = acos(zcomp/r);


    simde__m256d rthetaphi = simde_mm256_set_pd(0.0, phi, theta, r);

    int q = 0;
    if (r >= result[0]) { q += 4; }

    if (theta >= result[1]) { q += 2; }

    if (phi >= result[2]) { q += 1; }

    if (root->child[q] == NULL) {
        PolarNode_v10 *c = new_pnode_v10();
        simde__m256d cmp_res = simde_mm256_cmp_pd(rthetaphi, mid, SIMDE_CMP_LT_OQ);
    
        simde__m256d new_mins = simde_mm256_blendv_pd(mid, min, cmp_res);
        simde__m256d new_maxs = simde_mm256_blendv_pd(max, mid, cmp_res);
        simde_mm256_store_pd(&c->r_min, new_mins);
        simde_mm256_store_pd(&c->r_max, new_maxs);

        c->com_xcomp = xcomp;
        c->com_ycomp = ycomp;
        c->com_zcomp = zcomp;
        c->mass = m;
        c->body_index = body_idx;
        double actual_size_c_new = compute_node_actual_size_from_bounds(c->r_min, c->r_max, c->p_min, c->p_max, c->t_min, c->t_max);
        c->size_sq = actual_size_c_new * actual_size_c_new; FLOP(1); // Squaring

        root->child[q] = c;
        return;
    }
    polar_insert_vectorized(root->child[q], xcomp, ycomp, zcomp, m, body_idx);

    simde__m256d M = simde_mm256_set_pd(root->mass + m, root->mass + m, root->mass + m, 1.0);
    simde__m256d mass = simde_mm256_set1_pd(root->mass);
    simde__m256d root_coords = simde_mm256_load_pd(&root->com_xcomp);
    simde__m256d invoc_coords = simde_mm256_set_pd(xcomp, ycomp, zcomp, 1.0); // 1.0 * m + root->mass yields big M in last double.
    simde__m256d intermediate = simde_mm256_add_pd(simde_mm256_mul_pd(root_coords, mass), simde_mm256_mul_pd(invoc_coords, simde_mm256_set1_pd(m))); // TODO: Rewrite with FMA
    simde_mm256_store_pd(&root->com_xcomp, simde_mm256_div_pd(intermediate, M));
}

#if DEBUG
static void print_m256d(const char* name, simde__m256d vec) {
    double data[4];
    simde_mm256_storeu_pd(data, vec); // Store the vector data into an array

    printf("%s: [%.2f, %.2f, %.2f, %.2f]\n",
           name, data[0], data[1], data[2], data[3]);
}
#endif

// linearize tree by traversing with DFS
static int linearize_tree(PolarNode_v10 *node, double *x_array, double *y_array, double *z_array, double *m_array, int *index_array) {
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

void calculate_forces_v10(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {

    // Allocate root node
    PolarNode_v10 *root = new_pnode_v10();

    FLOP(13);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;
    root->is_internal = true;
    // Precompute root node's squared size
    double actual_size_root = compute_node_actual_size_from_bounds(root->r_min, root->r_max, root->p_min, root->p_max, root->t_min, root->t_max);
    root->size_sq = actual_size_root * actual_size_root; FLOP(1); // Squaring


    // build the tree
    for (int i = 0; i < n_bodies; ++i) {
        #ifdef DEBUG
            // printf("Inserting body %d, x:%f, y:%f, z:%f\n", i, bodies[i].x, bodies[i].y, bodies[i].z);
        #endif
       polar_insert_vectorized(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // linearize the tree
    // round up to the nearest multiple of BLOCK_SIZE
    size_t array_size_elements = ((n_bodies + BLOCK_SIZE - 1) / BLOCK_SIZE) * BLOCK_SIZE;
    size_t array_size_bytes = (array_size_elements) * sizeof(double);

    double *x_array = (double *)aligned_alloc(32, array_size_bytes);
    double *y_array = (double *)aligned_alloc(32, array_size_bytes);
    double *z_array = (double *)aligned_alloc(32, array_size_bytes);
    double *m_array = (double *)aligned_alloc(32, array_size_bytes);
    int *index_array = (int *)malloc(sizeof(int) * n_bodies);

    if (!x_array || !y_array || !z_array || !m_array || !index_array) {
        fprintf(stderr, "Failed to allocate memory for linearized arrays.\n");
        // Potentially free already allocated arrays if some succeeded before one failed
        if (x_array) free(x_array);
        if (y_array) free(y_array);
        if (z_array) free(z_array);
        if (m_array) free(m_array);
        if (index_array) free(index_array);
        exit(EXIT_FAILURE);
    }

    int count = linearize_tree(root, x_array, y_array, z_array, m_array, index_array);
    printf("Linearized tree with %d bodies.\n", count);

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
    }
    #endif

    // Pre-calculate trigonometric factors for each particle
    double *sin_phi_array = (double *)aligned_alloc(32, array_size_bytes);
    printf("Allocated sin_phi_array at %p (after sin_phi_array)\n", (void*)sin_phi_array);

    double *cos_phi_array = (double *)aligned_alloc(32, array_size_bytes);
    printf("Allocated cos_phi_array at %p (after cos_phi_array)\n", (void*)cos_phi_array);

    double *sin_theta_array = (double *)aligned_alloc(32, array_size_bytes);
    printf("Allocated sin_theta_array at %p (after sin_theta_array)\n", (void*)sin_theta_array);

    double *cos_theta_array = (double *)aligned_alloc(32, array_size_bytes);
    printf("Allocated cos_theta_array at %p (after cos_theta_array)\n", (void*)cos_theta_array);

    
    const simde__m256d eps = simde_mm256_set1_pd(1e-9);
    const simde__m256d one = simde_mm256_set1_pd(1.0);

    int i = 0;
    int limit_unrolled = count - (count % (BLOCK_SIZE * PRECOMPUTE_UNROLL_FACTOR));

    for (i = 0; i < limit_unrolled; i += BLOCK_SIZE*PRECOMPUTE_UNROLL_FACTOR) {
        // Load all vectors first to maximize memory bandwidth
            #define X(offset) LOAD_VECTORS(offset)
            UNROLL_LIST
            #undef X

            // Compute r_squared for all iterations (interleaved for ILP)
            #define X(offset) COMPUTE_R_SQUARED(offset)
            UNROLL_LIST
            #undef X

            // Compute square roots (high latency operations)
            #define X(offset) COMPUTE_SQRT(offset)
            UNROLL_LIST
            #undef X

            // Compute inverses (high latency operations)
            #define X(offset) COMPUTE_INVERSE(offset)
            UNROLL_LIST
            #undef X

            // Compute trig functions (dependent on inverses)
            #define X(offset) COMPUTE_TRIG(offset)
            UNROLL_LIST
            #undef X

            // Store all results
            #define X(offset) STORE_RESULTS(offset)
            UNROLL_LIST
            #undef X
    }

    for (; i < count; i+=BLOCK_SIZE){
        LOAD_VECTORS(0)
        COMPUTE_R_SQUARED(0)
        COMPUTE_SQRT(0)
        COMPUTE_INVERSE(0)
        COMPUTE_TRIG(0)
        STORE_RESULTS(0)
    }

    // Temporary arrays for force calculation
    double *temp_fr = (double *)aligned_calloc(32, array_size_bytes);
    double *temp_fphi = (double *)aligned_calloc(32, array_size_bytes);
    double *temp_ftheta = (double *)aligned_calloc(32, array_size_bytes);


    // Create linearized tree
    LinearizedTree linear_tree;
    linearize_tree_bfs(root, &linear_tree);

    // free the original tree
    free_tree_v10(root);

    for (int i = 0; i < count; i+=BLOCK_SIZE) {
        traverse_packed_linearized(&linear_tree, i, count,
                                    x_array, y_array, z_array, m_array,
                                    temp_fr, temp_fphi, temp_ftheta,
                                    sin_phi_array, cos_phi_array, sin_theta_array, cos_theta_array);
    }

    free_linearized_tree(&linear_tree);

    free(x_array);
    free(y_array);
    free(z_array);
    free(m_array);

    free(sin_phi_array);
    free(cos_phi_array);
    free(sin_theta_array);
    free(cos_theta_array);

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

    free(index_array);

    free(temp_fr);
    free(temp_fphi);
    free(temp_ftheta);


    #if DEBUG
    printf("Final forces (first 10, original order):\n");
    for (int i = 0; i < 10 && i < n_bodies; i++) {
        printf("Body %d: fr: %.10e, fphi: %.10e, ftheta: %.10e\n", i, fr[i], fphi[i], ftheta[i]);

    }
    #endif

}
