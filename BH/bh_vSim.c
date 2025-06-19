#include "bh.h"
#include "bh_vSim.h"
#include "body.h"
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"
#include "byte_counter.h"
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

typedef struct {
    uint32_t node_idx;
    simde__m256 mask;
} TraversalStackEntry;


/* node in polar Barnes–Hut tree */
typedef struct __attribute__((packed, aligned(32))) PolarNode_vSim {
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
    struct PolarNode_vSim *child[8];                  /* inner/outer × low/high angle x upper/lower angle    */
    bool is_internal;                            /* true if this node is not a leaf                          */
    double size_sq; /* squared size of the node*/
    uint32_t body_index;
} PolarNode_vSim;

void free_tree_vSim(PolarNode_vSim *node) {
    if (!node) return;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            free_tree_vSim(node->child[i]);
        }
    }
    free(node);
}

#define INVALID_NODE_IDX UINT32_MAX

typedef struct __attribute__((aligned(32))) {
    float com_xcomp, com_ycomp, com_zcomp;
    float mass;
    float size_sq;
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

#define BLOCK_SIZE 8      //should be multiple of 8 (or vector size of platform for floats)
#define PRECOMPUTE_UNROLL_FACTOR 2 // Unroll factor for precomputation of sin/cos values

#define LOAD_VECTORS(offset) \
    const simde__m256 x_##offset = simde_mm256_load_ps(&x_array[i + (offset)]); \
    const simde__m256 y_##offset = simde_mm256_load_ps(&y_array[i + (offset)]); \
    const simde__m256 z_##offset = simde_mm256_load_ps(&z_array[i + (offset)]);

#define COMPUTE_R_SQUARED(offset) \
    FLOP(8*3); \
    const simde__m256 r_xy_sq_angle_##offset = simde_mm256_fmadd_ps(y_##offset, y_##offset, simde_mm256_fmadd_ps(x_##offset, x_##offset, eps)); \
    const simde__m256 r1_sq_angle_##offset = simde_mm256_fmadd_ps(z_##offset, z_##offset, r_xy_sq_angle_##offset);

#define COMPUTE_SQRT(offset) \
    FLOP(2*8*1); \
    const simde__m256 r_xy_angle_##offset = simde_mm256_sqrt_ps(r_xy_sq_angle_##offset); \
    const simde__m256 r1_angle_##offset = simde_mm256_sqrt_ps(r1_sq_angle_##offset);

#define COMPUTE_INVERSE(offset) \
    FLOP(2*8*1); \
    const simde__m256 inv_r_xy_angle_##offset = simde_mm256_div_ps(one, r_xy_angle_##offset); \
    const simde__m256 inv_r1_angle_##offset = simde_mm256_rsqrt_ps(r1_sq_angle_##offset);

#define COMPUTE_TRIG(offset) \
    FLOP(4*8*1); \
    const simde__m256 cos_phi_##offset = simde_mm256_mul_ps(x_##offset, inv_r_xy_angle_##offset); \
    const simde__m256 sin_phi_##offset = simde_mm256_mul_ps(y_##offset, inv_r_xy_angle_##offset); \
    const simde__m256 cos_theta_##offset = simde_mm256_mul_ps(z_##offset, inv_r1_angle_##offset); \
    const simde__m256 sin_theta_##offset = simde_mm256_mul_ps(r_xy_angle_##offset, inv_r1_angle_##offset);

#define STORE_RESULTS(offset) \
    simde_mm256_store_ps(&sin_phi_array[i + (offset)], sin_phi_##offset); \
    simde_mm256_store_ps(&cos_phi_array[i + (offset)], cos_phi_##offset); \
    simde_mm256_store_ps(&sin_theta_array[i + (offset)], sin_theta_##offset); \
    simde_mm256_store_ps(&cos_theta_array[i + (offset)], cos_theta_##offset);

#if PRECOMPUTE_UNROLL_FACTOR == 4
    #define UNROLL_LIST \
        X(0) \
        X(8) \
        X(16) \
        X(24)
#elif PRECOMPUTE_UNROLL_FACTOR == 8
    #define UNROLL_LIST \
        X(0) \
        X(8) \
        X(16) \
        X(24) \
        X(32) \
        X(40) \
        X(48) \
        X(56)
#elif PRECOMPUTE_UNROLL_FACTOR == 2
    #define UNROLL_LIST \
        X(0) \
        X(8)
#else
    #define UNROLL_LIST \
        X(0)
#endif


// total nodes
static uint32_t count_nodes(PolarNode_vSim *node) {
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
static uint32_t count_total_children(struct PolarNode_vSim *node) {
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
static uint32_t linearize_tree_bfs(PolarNode_vSim *root, LinearizedTree *linear_tree) {
    if (!root) return INVALID_NODE_IDX;

    uint32_t total_nodes = count_nodes(root);
    uint32_t total_children = count_total_children(root);
    BYTE(total_nodes * sizeof(LinearNode));
    BYTE(total_children * sizeof(uint32_t));

    linear_tree->nodes = aligned_alloc(32, total_nodes * sizeof(LinearNode));
    linear_tree->child_indices = malloc(total_children * sizeof(uint32_t));
    linear_tree->node_count = total_nodes;
    linear_tree->child_array_size = total_children;

    if (!linear_tree->nodes || (total_children > 0 && !linear_tree->child_indices)) {
        fprintf(stderr, "Failed to allocate linearized tree memory\n");
        free_linearized_tree(linear_tree);
        return INVALID_NODE_IDX;
    }

    typedef struct { PolarNode_vSim *orig; uint32_t linear_idx; } QueueEntry;
    BYTE(total_nodes * sizeof(QueueEntry));
    QueueEntry *queue = malloc(total_nodes * sizeof(QueueEntry));
    uint32_t queue_head = 0, queue_tail = 0;
    uint32_t next_node_idx = 0;
    uint32_t next_child_idx = 0;

    queue[queue_tail++] = (QueueEntry){root, next_node_idx++};
    linear_tree->root_idx = 0;

    while (queue_head < queue_tail) {
        QueueEntry current = queue[queue_head++];
        PolarNode_vSim *orig_node = current.orig;
        uint32_t linear_idx = current.linear_idx;
        LinearNode *lin_node = &linear_tree->nodes[linear_idx];

        lin_node->com_xcomp = (float)orig_node->com_xcomp;
        lin_node->com_ycomp = (float)orig_node->com_ycomp;
        lin_node->com_zcomp = (float)orig_node->com_zcomp;
        lin_node->mass = (float)orig_node->mass;
        lin_node->size_sq = (float)orig_node->size_sq;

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
                                         simde__m256 x, simde__m256 y, simde__m256 z,
                                         simde__m256 particle_masses, simde__m256 mask,
                                         simde__m256 *f_r_accum, simde__m256 *f_phi_accum, simde__m256 *f_theta_accum,
                                         simde__m256 *f_x_accum, simde__m256 *f_y_accum, simde__m256 *f_z_accum,
                                         simde__m256 sin_phi, simde__m256 cos_phi,
                                         simde__m256 sin_theta, simde__m256 cos_theta) {

    float node_mass_scalar = node->mass;
    FLOP(1);
    if (node_mass_scalar == 0.0f) return;

    FLOP(1);
    const simde__m256 G_node_mass_vec = simde_mm256_set1_ps((float)G_SIM * node_mass_scalar);

    const simde__m256 node_pos_x = simde_mm256_set1_ps(node->com_xcomp);
    const simde__m256 node_pos_y = simde_mm256_set1_ps(node->com_ycomp);
    const simde__m256 node_pos_z = simde_mm256_set1_ps(node->com_zcomp);
    const simde__m256 one = simde_mm256_set1_ps(1.0f);
    const simde__m256 eps = simde_mm256_set1_ps(1e-9f);

    FLOP(3*8);
    const simde__m256 dx = simde_mm256_sub_ps(node_pos_x, x);
    const simde__m256 dy = simde_mm256_sub_ps(node_pos_y, y);
    const simde__m256 dz = simde_mm256_sub_ps(node_pos_z, z);

    FLOP(8 + 2*8);
    simde__m256 r_sq_geom = simde_mm256_mul_ps(dx, dx);
    r_sq_geom = simde_mm256_fmadd_ps(dy, dy, r_sq_geom);
    r_sq_geom = simde_mm256_fmadd_ps(dz, dz, r_sq_geom);

    FLOP(8 + 8 + 8*1 + 8);
    const simde__m256 r_sq_force = simde_mm256_add_ps(r_sq_geom, eps);
    const simde__m256 inv_r_force_sq = simde_mm256_div_ps(one, r_sq_force);
    const simde__m256 inv_r_force = simde_mm256_rsqrt_ps(r_sq_force);
    const simde__m256 inv_r_force_cubed = simde_mm256_mul_ps(inv_r_force, inv_r_force_sq);

    FLOP(2*8);
    const simde__m256 common_force_factor = simde_mm256_mul_ps(G_node_mass_vec,
                                                                simde_mm256_mul_ps(particle_masses, inv_r_force_cubed));
    FLOP(3*8);
    const simde__m256 force_x_cart = simde_mm256_mul_ps(common_force_factor, dx);
    const simde__m256 force_y_cart = simde_mm256_mul_ps(common_force_factor, dy);
    const simde__m256 force_z_cart = simde_mm256_mul_ps(common_force_factor, dz);

    FLOP(8* (8+8) );
    const simde__m256 Fxy_proj = simde_mm256_fmadd_ps(force_y_cart, sin_phi,
                                                       simde_mm256_mul_ps(force_x_cart, cos_phi));
    const simde__m256 force_r = simde_mm256_fmadd_ps(Fxy_proj, sin_theta,
                                                      simde_mm256_mul_ps(force_z_cart, cos_theta));
    const simde__m256 force_phi = simde_mm256_fnmadd_ps(force_x_cart, sin_phi,
                                                         simde_mm256_mul_ps(force_y_cart, cos_phi));
    const simde__m256 force_theta = simde_mm256_fnmadd_ps(force_z_cart, sin_theta,
                                                          simde_mm256_mul_ps(Fxy_proj, cos_theta));

    FLOP(3*8);
    *f_r_accum = simde_mm256_blendv_ps(*f_r_accum, simde_mm256_add_ps(*f_r_accum, force_r), mask);
    *f_phi_accum = simde_mm256_blendv_ps(*f_phi_accum, simde_mm256_add_ps(*f_phi_accum, force_phi), mask);
    *f_theta_accum = simde_mm256_blendv_ps(*f_theta_accum, simde_mm256_add_ps(*f_theta_accum, force_theta), mask);

    FLOP(3*8);
    *f_x_accum = simde_mm256_blendv_ps(*f_x_accum, simde_mm256_add_ps(*f_x_accum, force_x_cart), mask);
    *f_y_accum = simde_mm256_blendv_ps(*f_y_accum, simde_mm256_add_ps(*f_y_accum, force_y_cart), mask);
    *f_z_accum = simde_mm256_blendv_ps(*f_z_accum, simde_mm256_add_ps(*f_z_accum, force_z_cart), mask);
}

// Traversal function using linearized tree
static void traverse_packed_linearized_iterative(const LinearizedTree *tree, int start_body_idx, int n_total_particles_linearized,
                                             float *x_array, float *y_array, float *z_array, float *m_array,
                                             float *f_r, float *f_phi, float *f_theta,
                                             float *f_x, float *f_y, float *f_z,
                                             float *sin_phi_array, float *cos_phi_array,
                                             float *sin_theta_array, float *cos_theta_array) {
    if (!tree || !tree->nodes) return;

    // Initial Setup
    simde__m256 x = simde_mm256_load_ps(&x_array[start_body_idx]);
    simde__m256 y = simde_mm256_load_ps(&y_array[start_body_idx]);
    simde__m256 z = simde_mm256_load_ps(&z_array[start_body_idx]);
    simde__m256 m = simde_mm256_load_ps(&m_array[start_body_idx]);

    simde__m256 f_r_vec = simde_mm256_load_ps(&f_r[start_body_idx]);
    simde__m256 f_phi_vec = simde_mm256_load_ps(&f_phi[start_body_idx]);
    simde__m256 f_theta_vec = simde_mm256_load_ps(&f_theta[start_body_idx]);

    simde__m256 f_x_vec = simde_mm256_load_ps(&f_x[start_body_idx]);
    simde__m256 f_y_vec = simde_mm256_load_ps(&f_y[start_body_idx]);
    simde__m256 f_z_vec = simde_mm256_load_ps(&f_z[start_body_idx]);

    simde__m256 sin_phi_vec = simde_mm256_load_ps(&sin_phi_array[start_body_idx]);
    simde__m256 cos_phi_vec = simde_mm256_load_ps(&cos_phi_array[start_body_idx]);
    simde__m256 sin_theta_vec = simde_mm256_load_ps(&sin_theta_array[start_body_idx]);
    simde__m256 cos_theta_vec = simde_mm256_load_ps(&cos_theta_array[start_body_idx]);

    uint32_t mask_elements_int[BLOCK_SIZE];
    int particles_in_this_block = n_total_particles_linearized - start_body_idx;
    for(int k = 0; k < BLOCK_SIZE; ++k) {
        mask_elements_int[k] = (k < particles_in_this_block) ? UINT32_MAX : 0;
    }
    simde__m256 initial_active_mask = simde_mm256_castsi256_ps(simde_mm256_load_si256((simde__m256i*)mask_elements_int));

    // Iterative Traversal Logic 
    #define STACK_CAPACITY 256 
    TraversalStackEntry stack[STACK_CAPACITY];
    int stack_top = 0;

    // Push the root node onto the stack to start the traversal.
    if (tree->root_idx != INVALID_NODE_IDX) {
        stack[stack_top++] = (TraversalStackEntry){.node_idx = tree->root_idx, .mask = initial_active_mask};
    }

    while (stack_top > 0) {
        TraversalStackEntry current = stack[--stack_top];
        uint32_t node_idx = current.node_idx;
        simde__m256 mask = current.mask;

        if (simde_mm256_movemask_ps(mask) == 0x0) {
            continue;
        }

        const LinearNode *node = &tree->nodes[node_idx];

        // MAC Test (Multipole Acceptance Criterion)
        FLOP(3*8);
        simde__m256 dx = simde_mm256_sub_ps(simde_mm256_set1_ps(node->com_xcomp), x);
        simde__m256 dy = simde_mm256_sub_ps(simde_mm256_set1_ps(node->com_ycomp), y);
        simde__m256 dz = simde_mm256_sub_ps(simde_mm256_set1_ps(node->com_zcomp), z);

        FLOP(8+16+16);
        simde__m256 distance2 = simde_mm256_fmadd_ps(dx, dx, simde_mm256_fmadd_ps(dy, dy, simde_mm256_mul_ps(dz, dz)));

        simde__m256 size2 = simde_mm256_set1_ps(node->size_sq);
        FLOP(8);
        simde__m256 mac_threshold = simde_mm256_mul_ps(simde_mm256_set1_ps(THETA2), distance2);
        FLOP(8);
        simde__m256 mac_satisfied = simde_mm256_cmp_ps(size2, mac_threshold, SIMDE_CMP_LT_OQ);

        // Interact with particles that satisfy the MAC or if the node is a leaf.
        simde__m256 interact_mask = !node->child_count ? mask : simde_mm256_and_ps(mask, mac_satisfied);

        if (simde_mm256_movemask_ps(interact_mask) != 0x0) {
            polar_force_packed_linearized(node, x, y, z, m, interact_mask,
                                          &f_r_vec, &f_phi_vec, &f_theta_vec,
                                          &f_x_vec, &f_y_vec, &f_z_vec,
                                          sin_phi_vec, cos_phi_vec, sin_theta_vec, cos_theta_vec);
        }

        // For internal nodes, push children to the stack for particles that did not satisfy the MAC.
        if (node->child_count) {
            simde__m256 recurse_mask = simde_mm256_andnot_ps(mac_satisfied, mask);
            if (simde_mm256_movemask_ps(recurse_mask) != 0x0) {
                uint32_t child_start = node->child_start;
                // Prefetch children nodes
                for (uint8_t i = 0; i < node->child_count; i++) {
                    __builtin_prefetch(&tree->nodes[tree->child_indices[child_start + i]], 0, 3);
                }

                for (uint8_t i = 0; i < node->child_count; i++) {
                    if (stack_top >= STACK_CAPACITY) {
                        fprintf(stderr, "Fatal: Traversal stack overflow. Increase STACK_CAPACITY.\n");
                        exit(EXIT_FAILURE);
                    }
                    uint32_t child_idx = tree->child_indices[child_start + i];
                    stack[stack_top++] = (TraversalStackEntry){.node_idx = child_idx, .mask = recurse_mask};
                }
            }
        }
    } 

    // Store final results
    simde_mm256_store_ps(&f_r[start_body_idx], f_r_vec);
    simde_mm256_store_ps(&f_phi[start_body_idx], f_phi_vec);
    simde_mm256_store_ps(&f_theta[start_body_idx], f_theta_vec);

    simde_mm256_store_ps(&f_x[start_body_idx], f_x_vec);
    simde_mm256_store_ps(&f_y[start_body_idx], f_y_vec);
    simde_mm256_store_ps(&f_z[start_body_idx], f_z_vec);
}


static void* aligned_calloc(size_t alignment, size_t size) {
    void* ptr = aligned_alloc(alignment, size);
    if (ptr) {
        memset(ptr, 0, size);
    }
    return ptr;
}


static inline bool is_leaf(PolarNode_vSim *node) {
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


PolarNode_vSim *new_pnode_vSim(void)
{
    char* p;
    p = aligned_calloc(32, sizeof(PolarNode_vSim));
    return (PolarNode_vSim *)p;
}

static void polar_insert_vectorized(PolarNode_vSim *root,  double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    FLOP(0);

    double result[4];
    simde__m256d min = simde_mm256_load_pd(&root->r_min);
    simde__m256d max = simde_mm256_load_pd(&root->r_max);
    simde__m256d added = simde_mm256_add_pd(min, max);
    simde__m256d mid = simde_mm256_mul_pd(added, simde_mm256_set1_pd(0.5));
    simde_mm256_store_pd(result, mid);
    if (!root->is_internal) {                  /* first subdivision            */
        // simde__m256d coords = _mm256_load_pd(root);
        // simde__m256d r2 = _mm256_mul_pd(coords, coords);
        // simde__m256d shuffled = _mm256_permute4x64_pd(r2, _MM_SHUFFLE(3, 0, 1, 2));
        // simde__m256d hadd = _mm256_hadd_pd(r2, shuffled);

        double r = sqrt(root->com_xcomp*root->com_xcomp + root->com_ycomp*root->com_ycomp + root->com_zcomp*root->com_zcomp);
        double theta = atan2(root->com_ycomp, root->com_xcomp);
        double phi = acos(root->com_zcomp/r);

        simde__m256d rthetaphi = simde_mm256_set_pd(0.0, phi, theta, r);

        

        PolarNode_vSim *c = new_pnode_vSim();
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
        PolarNode_vSim *c = new_pnode_vSim();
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
    } else {
        polar_insert_vectorized(root->child[q], xcomp, ycomp, zcomp, m, body_idx);
    }

    double root_mass_plus_m = root->mass + m;
    simde__m256d M = simde_mm256_set_pd(1.0, root_mass_plus_m, root_mass_plus_m, root_mass_plus_m);
    simde__m256d mass = simde_mm256_set_pd(1.0, root->mass, root->mass, root->mass);
    simde__m256d root_coords = simde_mm256_load_pd(&root->com_xcomp);
    simde__m256d invoc_coords = simde_mm256_set_pd(1.0, zcomp, ycomp, xcomp); // 1.0 * m + root->mass yields big M in last double.
    simde__m256d root_coords_x_mass = simde_mm256_mul_pd(root_coords, mass);
    simde__m256d intermediate = simde_mm256_fmadd_pd(invoc_coords, simde_mm256_set1_pd(m), root_coords_x_mass); // FMA for better performance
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
static int linearize_tree(PolarNode_vSim *node, float *x_array, float *y_array, float *z_array, float *m_array, int *index_array) {
    if (!node) return 0;

    if (is_leaf(node)){
        #if DEBUG
        printf("Leaf node found at (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
        #endif

        *x_array = (float)node->com_xcomp;
        *y_array = (float)node->com_ycomp;
        *z_array = (float)node->com_zcomp;
        *m_array = (float)node->mass;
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

void calculate_forces_vSim(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta,
                          double *fx, double *fy, double *fz) {

    // Allocate root node
    PolarNode_vSim *root = new_pnode_vSim();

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
    size_t array_size_bytes = (array_size_elements) * sizeof(float);

    BYTE(4*array_size_bytes);
    float *x_array = (float *)aligned_alloc(32, array_size_bytes);
    float *y_array = (float *)aligned_alloc(32, array_size_bytes);
    float *z_array = (float *)aligned_alloc(32, array_size_bytes);
    float *m_array = (float *)aligned_alloc(32, array_size_bytes);
    BYTE(sizeof(int) * n_bodies);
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

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
    }
    #endif

    // Pre-calculate trigonometric factors for each particle
    BYTE(array_size_bytes * 4);
    float *sin_phi_array = (float *)aligned_alloc(32, array_size_bytes);
    float *cos_phi_array = (float *)aligned_alloc(32, array_size_bytes);
    float *sin_theta_array = (float *)aligned_alloc(32, array_size_bytes);
    float *cos_theta_array = (float *)aligned_alloc(32, array_size_bytes);

    
    const simde__m256 eps = simde_mm256_set1_ps(1e-9f);
    const simde__m256 one = simde_mm256_set1_ps(1.0f);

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
    float *temp_fr = (float *)aligned_calloc(32, array_size_bytes);
    float *temp_fphi = (float *)aligned_calloc(32, array_size_bytes);
    float *temp_ftheta = (float *)aligned_calloc(32, array_size_bytes);

    float *temp_fx = (float *)aligned_calloc(32, array_size_bytes);
    float *temp_fy = (float *)aligned_calloc(32, array_size_bytes);
    float *temp_fz = (float *)aligned_calloc(32, array_size_bytes);

    // Create linearized tree
    LinearizedTree linear_tree;
    linearize_tree_bfs(root, &linear_tree);

    // free the original tree
    free_tree_vSim(root);

    for (int i = 0; i < count; i+=BLOCK_SIZE) {
        traverse_packed_linearized_iterative(&linear_tree, i, count,
                                           x_array, y_array, z_array, m_array,
                                           temp_fr, temp_fphi, temp_ftheta,
                                           temp_fx, temp_fy, temp_fz,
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
                fr[original_idx] = (double)temp_fr[i];    // Convert float to double
                fphi[original_idx] = (double)temp_fphi[i]; // Convert float to double
                ftheta[original_idx] = (double)temp_ftheta[i]; // Convert float to double
                fx[original_idx] = (double)temp_fx[i];    // Convert float to double
                fy[original_idx] = (double)temp_fy[i];    // Convert float to double
                fz[original_idx] = (double)temp_fz[i];    // Convert float to double
            } else {
                 fprintf(stderr, "Warning: Invalid original_idx %d from index_array[%d] during reordering.\n", original_idx, i);
            }
        }
    }

    free(index_array);

    free(temp_fr);
    free(temp_fphi);
    free(temp_ftheta);

    free(temp_fx);
    free(temp_fy);
    free(temp_fz);


    #if DEBUG
    printf("Final forces (first 10, original order):\n");
    for (int i = 0; i < 10 && i < n_bodies; i++) {
        printf("Body %d: fr: %.10e, fphi: %.10e, ftheta: %.10e\n", i, fr[i], fphi[i], ftheta[i]);

    }
    #endif

}
