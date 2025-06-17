#include "bh.h"
#include "bh_v8.h"
#include "body.h"
#include "perf.h"
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"
#include "byte_counter.h"
#include <string.h>

// Global accumulator variables for force calculation performance
#ifdef MICRO_PERFORMANCE_METRICS
static long force_calculation_cycles_total = 0;
static long force_calculation_instructions_total = 0;
PERF_COUNTER_SETUP(force_calculation_single);
#endif

#if defined(__SSE2__) || defined(__aarch64__)
    #include <simde/x86/avx2.h>
    #include <simde/x86/fma.h>
    #include <simde/x86/svml.h>
    #include <simde/arm/neon.h>
#else
    #warning SSE2/NEON support is not available. Code will not compile.
#endif

#if defined(__ARM_NEON) || defined(__aarch64__)
    #include <arm_neon.h>
    typedef float64x2_t vec_native;
#else
    typedef simde__m256d vec_native;
#endif

typedef struct {
    char *memory;
    size_t total_size;
    size_t offset;
} Arena;


static void free_tree_v6(PolarNode_v6 *node) {
    if (!node) return;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            free_tree_v6(node->child[i]);
        }
    }
    free(node);
}


static void print_m256d(const char* name, simde__m256d vec) {
    double data[4];
    simde_mm256_storeu_pd(data, vec); // Store the vector data into an array

    printf("%s: [%.2f, %.2f, %.2f, %.2f]\n",
           name, data[0], data[1], data[2], data[3]);
}


static void print_float64(const char* name, float64x2_t vec) {
    double data[2];
    vst1q_f64(data, vec); // Store the vector data into an array

    printf("%s: [%.10f, %.8f]\n",
           name, data[0], data[1]);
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

#ifdef __AVX2__
#define BLOCK_SIZE 4      //should be multiple of 4 (or vector size of platform)
#else
#define BLOCK_SIZE 2      //should be multiple of 2 (or vector size of platform)
#endif
#define PRECOMPUTE_UNROLL_FACTOR 2 // Unroll factor for precomputation of sin/cos values

#define ALIGNMENT 32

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
static uint32_t count_nodes(PolarNode_v6 *node) {
    if (!node) return 0;

    uint32_t count = 1; // Count this node
    if (node->is_leaf) {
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
static uint32_t count_total_children(struct PolarNode_v6 *node) {
    if (!node) return 0;

    uint32_t total_children = 0;
    if (node->is_leaf) {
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
static uint32_t linearize_tree_bfs(PolarNode_v6 *root, LinearizedTree *linear_tree) {
    if (!root) return INVALID_NODE_IDX;

    uint32_t total_nodes = count_nodes(root);
    uint32_t total_children = count_total_children(root);
    BYTE(total_nodes * sizeof(LinearNode));
    BYTE(total_children * sizeof(uint32_t));

    linear_tree->nodes = (LinearNode *)aligned_alloc(ALIGNMENT, total_nodes * sizeof(LinearNode));
    linear_tree->child_indices = (uint32_t *)malloc(total_children * sizeof(uint32_t));
    linear_tree->node_count = total_nodes;
    linear_tree->child_array_size = total_children;

    if (!linear_tree->nodes || (total_children > 0 && !linear_tree->child_indices)) {
        fprintf(stderr, "Failed to allocate linearized tree memory\n");
        free_linearized_tree(linear_tree);
        return INVALID_NODE_IDX;
    }

    typedef struct { PolarNode_v6 *orig; uint32_t linear_idx; } QueueEntry;
    BYTE(total_nodes * sizeof(QueueEntry));
    QueueEntry *queue = (QueueEntry *)malloc(total_nodes * sizeof(QueueEntry));
    uint32_t queue_head = 0, queue_tail = 0;
    uint32_t next_node_idx = 0;
    uint32_t next_child_idx = 0;

    queue[queue_tail++] = (QueueEntry){root, next_node_idx++};
    linear_tree->root_idx = 0;

    while (queue_head < queue_tail) {
        QueueEntry current = queue[queue_head++];
        PolarNode_v6 *orig_node = current.orig;
        uint32_t linear_idx = current.linear_idx;
        LinearNode *lin_node = &linear_tree->nodes[linear_idx];

        lin_node->com_xcomp = orig_node->com_xcomp;
        lin_node->com_ycomp = orig_node->com_ycomp;
        lin_node->com_zcomp = orig_node->com_zcomp;
        lin_node->mass = orig_node->mass;
        lin_node->size_sq = orig_node->size_sq;

        if (orig_node->is_leaf) {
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
                                         vec_native x, vec_native y, vec_native z,
                                         vec_native particle_masses, vec_native mask,
                                         vec_native *f_r_accum, vec_native *f_phi_accum, vec_native *f_theta_accum,
                                         vec_native sin_phi, vec_native cos_phi,
                                         vec_native sin_theta, vec_native cos_theta) {

    #if DEBUG
    printf("ENTERING FORCE\n");
    print_float64("x", x);
    print_float64("particle_masses", particle_masses);
    #endif

    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_START(force_calculation_single);
    #endif

    double node_mass_scalar = node->mass;
    FLOP(1);
    if (node_mass_scalar == 0.0) {
        #ifdef MICRO_PERFORMANCE_METRICS
        PERF_STOP(force_calculation_single);
        force_calculation_cycles_total += PERF_GET_CYCLES(force_calculation_single);
        force_calculation_instructions_total += PERF_GET_INSTRUCTIONS(force_calculation_single);
        #endif
        return;
    }

    FLOP(1);
    #ifdef __AVX2__
    const simde__m256d G_node_mass_vec = simde_mm256_set1_pd(G * node_mass_scalar);

    const simde__m256d node_pos_x = simde_mm256_set1_pd(node->com_xcomp);
    const simde__m256d node_pos_y = simde_mm256_set1_pd(node->com_ycomp);
    const simde__m256d node_pos_z = simde_mm256_set1_pd(node->com_zcomp);
    const simde__m256d one = simde_mm256_set1_pd(1.0);
    const simde__m256d eps = simde_mm256_set1_pd(1e-9);
    #elif defined(__aarch64__)
    const float64x2_t G_node_mass_vec = vdupq_n_f64(G * node_mass_scalar);
    const float64x2_t node_pos_x = vdupq_n_f64(node->com_xcomp);
    const float64x2_t node_pos_y = vdupq_n_f64(node->com_ycomp);
    const float64x2_t node_pos_z = vdupq_n_f64(node->com_zcomp);
    const float64x2_t one = vdupq_n_f64(1.0);
    const float64x2_t eps = vdupq_n_f64(1e-9);
    #endif

    FLOP(3*4);
    #ifdef __AVX2__
    const simde__m256d dx = simde_mm256_sub_pd(node_pos_x, x);
    const simde__m256d dy = simde_mm256_sub_pd(node_pos_y, y);
    const simde__m256d dz = simde_mm256_sub_pd(node_pos_z, z);
    #elif defined(__aarch64__)
    const float64x2_t dx = vsubq_f64(node_pos_x, x);
    const float64x2_t dy = vsubq_f64(node_pos_y, y);
    const float64x2_t dz = vsubq_f64(node_pos_z, z);
    #endif

    FLOP(4 + 2*8);
    #ifdef __AVX2__
    simde__m256d r_sq_geom = simde_mm256_mul_pd(dx, dx);
    r_sq_geom = simde_mm256_fmadd_pd(dy, dy, r_sq_geom);
    r_sq_geom = simde_mm256_fmadd_pd(dz, dz, r_sq_geom);
    #elif defined(__aarch64__)
    float64x2_t r_sq_geom = vmulq_f64(dx, dx);
    r_sq_geom = vmlaq_f64(r_sq_geom, dy, dy);
    r_sq_geom = vmlaq_f64(r_sq_geom, dz, dz);
    #endif

    FLOP(4 + 4 + 4*12 + 4);
    #ifdef __AVX2__
    const simde__m256d r_sq_force = simde_mm256_add_pd(r_sq_geom, eps);
    const simde__m256d inv_r_force_sq = simde_mm256_div_pd(one, r_sq_force);
    const simde__m256d inv_r_force = simde_mm256_sqrt_pd(inv_r_force_sq);
    const simde__m256d inv_r_force_cubed = simde_mm256_mul_pd(inv_r_force, inv_r_force_sq);
    #elif defined(__aarch64__)
    // Convert f64 input to f32 for hardware approximations
    // float32x2_t r_sq_force_f32 = vcvt_f32_f64(vaddq_f64(r_sq_geom, eps));

    // // Pure hardware estimates (fastest)
    // float32x2_t inv_r_force_sq_est = vrecpe_f32(r_sq_force_f32);
    // float32x2_t inv_r_force_est = vrsqrte_f32(r_sq_force_f32);

    // // Convert results back to f64 and compute final values
    // const float64x2_t r_sq_force = vaddq_f64(r_sq_geom, eps);
    // const float64x2_t inv_r_force_sq = vcvt_f64_f32(inv_r_force_sq_est);
    // const float64x2_t inv_r_force = vcvt_f64_f32(inv_r_force_est);

    // // Final multiplication in f64 precision
    // const float64x2_t inv_r_force_cubed = vmulq_f64(inv_r_force, inv_r_force_sq);


       float64x2_t r_sq_force = vaddq_f64(r_sq_geom, eps);
       float64x2_t inv_r_force_sq = vdivq_f64(one, r_sq_force);
       float64x2_t inv_r_force = vsqrtq_f64(inv_r_force_sq);
       float64x2_t inv_r_force_cubed = vmulq_f64(inv_r_force, inv_r_force_sq);
       #if DEBUG
        print_float64("r_sq_force", r_sq_force);
        print_float64("inv_r_force_sq", inv_r_force_sq);
        print_float64("inv_r_force", inv_r_force);
        print_float64("inv_r_force_cubed", inv_r_force_cubed);
    #endif
    #endif

    FLOP(2*4);
    #ifdef __AVX2__
    const simde__m256d common_force_factor = simde_mm256_mul_pd(G_node_mass_vec,
                                                                simde_mm256_mul_pd(particle_masses, inv_r_force_cubed));
    FLOP(3*4);
    const simde__m256d force_x_cart = simde_mm256_mul_pd(common_force_factor, dx);
    const simde__m256d force_y_cart = simde_mm256_mul_pd(common_force_factor, dy);
    const simde__m256d force_z_cart = simde_mm256_mul_pd(common_force_factor, dz);
    #elif defined(__aarch64__)
    const float64x2_t common_force_factor = vmulq_f64(G_node_mass_vec,
                                                      vmulq_f64(particle_masses, inv_r_force_cubed));
    FLOP(3*4);
    const float64x2_t force_x_cart = vmulq_f64(common_force_factor, dx);
    const float64x2_t force_y_cart = vmulq_f64(common_force_factor, dy);
    const float64x2_t force_z_cart = vmulq_f64(common_force_factor, dz);

    #if DEBUG
    print_float64("common_force_factor", common_force_factor);
    print_float64("force_x_cart", force_x_cart);
    #endif
    #endif

    FLOP(4* (4+8) );
    #ifdef __AVX2__
    const simde__m256d Fxy_proj = simde_mm256_fmadd_pd(force_y_cart, sin_phi,
                                                       simde_mm256_mul_pd(force_x_cart, cos_phi));
    const simde__m256d force_r = simde_mm256_fmadd_pd(Fxy_proj, sin_theta,
                                                      simde_mm256_mul_pd(force_z_cart, cos_theta));
    const simde__m256d force_phi = simde_mm256_fnmadd_pd(force_x_cart, sin_phi,
                                                         simde_mm256_mul_pd(force_y_cart, cos_phi));
    const simde__m256d force_theta = simde_mm256_fnmadd_pd(force_z_cart, sin_theta,
                                                          simde_mm256_mul_pd(Fxy_proj, cos_theta));
    #elif defined(__aarch64__)
    // const float64x2_t Fxy_proj = vmlaq_f64(vmulq_f64(force_y_cart, sin_phi),
    //                                          vmulq_f64(force_x_cart, cos_phi), force_y_cart);
    // const float64x2_t force_r = vmlaq_f64(vmulq_f64(Fxy_proj, sin_theta),
    //                                          vmulq_f64(force_z_cart, cos_theta), Fxy_proj);
    // const float64x2_t force_phi = vmlsq_f64(vmulq_f64(force_x_cart, sin_phi),
    //                                             vmulq_f64(force_y_cart, cos_phi), force_x_cart);
    // const float64x2_t force_theta = vmlsq_f64(vmulq_f64(force_z_cart, sin_theta),
    //                                               vmulq_f64(Fxy_proj, cos_theta), force_z_cart);
    //
    const float64x2_t Fxy_proj = vmlaq_f64(vmulq_f64(force_y_cart, sin_phi),
                                           force_x_cart, cos_phi);
    const float64x2_t force_r = vmlaq_f64(vmulq_f64(Fxy_proj, sin_theta),
                                          force_z_cart, cos_theta);
    const float64x2_t force_phi = vmlsq_f64(vmulq_f64(force_y_cart, cos_phi),
                                            force_x_cart, sin_phi);
    const float64x2_t force_theta = vmlsq_f64(vmulq_f64(Fxy_proj, cos_theta),
                                              force_z_cart, sin_theta);

    #if DEBUG
    print_float64("Fxy_proj", Fxy_proj);
    print_float64("force_r", force_r);
    print_float64("force_phi", force_phi);
    #endif
    #endif

    FLOP(3*4);
    #ifdef __AVX2__
    *f_r_accum = simde_mm256_blendv_pd(*f_r_accum, simde_mm256_add_pd(*f_r_accum, force_r), mask);
    *f_phi_accum = simde_mm256_blendv_pd(*f_phi_accum, simde_mm256_add_pd(*f_phi_accum, force_phi), mask);
    *f_theta_accum = simde_mm256_blendv_pd(*f_theta_accum, simde_mm256_add_pd(*f_theta_accum, force_theta), mask);
    #elif defined(__aarch64__)
    // uint64x2_t add_mask = vcltq_f64(mask, vdupq_n_f64(0.0));
    // #if DEBUG
    // print_float64("mask", mask);
    // print_float64("force_r", force_r);
    // print_float64("vreinterpretq_u64_f64(force_r)", vreinterpretq_u64_f64(force_r));
    // #endif

    // // CHECK THISS FRRR
    // // Apply mask to forces (zero them where we shouldn't add)
    // float64x2_t masked_force_r = vreinterpretq_f64_u64(
    //     vandq_u64(vreinterpretq_u64_f64(force_r), add_mask));
    // float64x2_t masked_force_phi = vreinterpretq_f64_u64(
    //     vandq_u64(vreinterpretq_u64_f64(force_phi), add_mask));
    // float64x2_t masked_force_theta = vreinterpretq_f64_u64(
    //     vandq_u64(vreinterpretq_u64_f64(force_theta), add_mask));

    // // Unconditionally add the masked forces
    // *f_r_accum = vaddq_f64(*f_r_accum, masked_force_r);
    // #if DEBUG
    // print_float64("f_r_accum", *f_r_accum);
    // #endif
    // *f_phi_accum = vaddq_f64(*f_phi_accum, masked_force_phi);
    // *f_theta_accum = vaddq_f64(*f_theta_accum, masked_force_theta);
    //
    //
    uint64x2_t is_nan = ~vceqq_f64(mask, mask);  // NOT of equality check

        // Check for negative values
        uint64x2_t is_negative = vcltq_f64(mask, vdupq_n_f64(0.0));

        // Should add if mask is NaN OR mask is negative
        uint64x2_t should_add = vorrq_u64(is_nan, is_negative);
    #if DEBUG
    print_float64("mask", mask);
    print_float64("should_add", should_add);
    #endif

    // Method 1: Using blend-like behavior
    float64x2_t new_f_r = vaddq_f64(*f_r_accum, force_r);
    *f_r_accum = vbslq_f64(should_add, new_f_r, *f_r_accum);

    float64x2_t new_f_phi = vaddq_f64(*f_phi_accum, force_phi);
    *f_phi_accum = vbslq_f64(should_add, new_f_phi, *f_phi_accum);

    float64x2_t new_f_theta = vaddq_f64(*f_theta_accum, force_theta);
    *f_theta_accum = vbslq_f64(should_add, new_f_theta, *f_theta_accum);
    #endif


    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_STOP(force_calculation_single);
    force_calculation_cycles_total += PERF_GET_CYCLES(force_calculation_single);
    force_calculation_instructions_total += PERF_GET_INSTRUCTIONS(force_calculation_single);
    #endif
}

// Optimized recursive traversal using linearized tree
static void recurse_linearized(const LinearizedTree *tree, uint32_t node_idx,
                              vec_native x, vec_native y, vec_native z,
                              vec_native m, vec_native mask,
                              vec_native *f_x, vec_native *f_y, vec_native *f_z,
                              vec_native sin_phi, vec_native cos_phi,
                              vec_native sin_theta, vec_native cos_theta) {
    #ifdef __AVX2__
    if (node_idx == INVALID_NODE_IDX || simde_mm256_movemask_pd(mask) == 0x0) {
        return;
    }
    #elif defined(__aarch64__)
    if (node_idx == INVALID_NODE_IDX) {
        #if DEBUG
        printf("invalid node idx\n");
        #endif
        return;
    }

    // Extract sign bits from the two double values
    uint64x2_t sign_bits = vreinterpretq_u64_f64(mask);
    uint64x2_t sign_mask = vshrq_n_u64(sign_bits, 63); // Shift right by 63 to get sign bit
    #if DEBUG
    printf("=========\n");
    print_float64("mask", mask);
    print_float64("sign_mask", sign_mask);
    // printf("simde_mm256_movemask_pd(mask): %f", simde_mm256_movemask_pd(mask));
    #endif

    // Check if any sign bit is set (equivalent to movemask != 0)
    uint64x1_t combined = vorr_u64(vget_low_u64(sign_mask), vget_high_u64(sign_mask));
    #if DEBUG
    printf("combined: %llu\n", vget_lane_u64(combined, 0));
    #endif
    if (vget_lane_u64(combined, 0) == 0) {
        #if DEBUG
        printf("No interaction needed, returning early.\n");
        #endif
        return;
    }
    #endif

    const LinearNode *node = &tree->nodes[node_idx];

    // Fast MAC test using precomputed squared size
    FLOP(3*4);
    #ifdef __AVX2__
    simde__m256d dx = simde_mm256_sub_pd(simde_mm256_set1_pd(node->com_xcomp), x);
    simde__m256d dy = simde_mm256_sub_pd(simde_mm256_set1_pd(node->com_ycomp), y);
    simde__m256d dz = simde_mm256_sub_pd(simde_mm256_set1_pd(node->com_zcomp), z);
    #elif defined(__aarch64__)
    float64x2_t dx = vsubq_f64(vdupq_n_f64(node->com_xcomp), x);
    float64x2_t dy = vsubq_f64(vdupq_n_f64(node->com_ycomp), y);
    float64x2_t dz = vsubq_f64(vdupq_n_f64(node->com_zcomp), z);
    #endif

    FLOP(4+8+8);
    #ifdef __AVX2__
    simde__m256d distance2 = simde_mm256_fmadd_pd(dx, dx,
                             simde_mm256_fmadd_pd(dy, dy,
                             simde_mm256_mul_pd(dz, dz)));
    #elif defined(__aarch64__)
    float64x2_t distance2 = vaddq_f64(vmulq_f64(dx, dx),
                             vaddq_f64(vmulq_f64(dy, dy),
                             vmulq_f64(dz, dz)));
    #endif

    #ifdef __AVX2__
    simde__m256d size2 = simde_mm256_set1_pd(node->size_sq);
    FLOP(4);
    simde__m256d mac_threshold = simde_mm256_mul_pd(simde_mm256_set1_pd(THETA2), distance2);
    FLOP(4);
    simde__m256d mac_satisfied = simde_mm256_cmp_pd(size2, mac_threshold, SIMDE_CMP_LT_OQ);

    simde__m256d interact_mask = !node->child_count ? mask :
                                simde_mm256_and_pd(mask, mac_satisfied);
    #elif defined(__aarch64__)
    float64x2_t size2 = vdupq_n_f64(node->size_sq);
    FLOP(4);
    float64x2_t mac_threshold = vmulq_f64(vdupq_n_f64(THETA2), distance2);
    FLOP(4);
    float64x2_t mac_satisfied = vcltq_f64(size2, mac_threshold);
    #if DEBUG
    print_float64("mac_satisfied", mac_satisfied);
    #endif
    float64x2_t interact_mask;
    printf("!node_children: %d\n", !node->child_count);
    if (!node->child_count) {
        interact_mask = mask;
    } else {
        interact_mask = vreinterpretq_f64_u64(
            vandq_u64(vreinterpretq_u64_f64(mask), vreinterpretq_u64_f64(mac_satisfied))
        );
    }
    #endif

    #ifdef __AVX2__
    if (simde_mm256_movemask_pd(interact_mask) != 0x0) {
        polar_force_packed_linearized(node, x, y, z, m, interact_mask,
                                     f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
    }
    #elif defined(__aarch64__)
    uint32x2_t tmp = vorr_u32(vget_low_u32(interact_mask), vget_high_u32(interact_mask));
    uint32_t result = vget_lane_u32(vorr_u32(tmp, vext_u32(tmp, tmp, 1)), 0);
    printf("result: %d\n", result);
    #if DEBUG
    print_float64("interact_mask", interact_mask);
    #endif
    if (result) {
        polar_force_packed_linearized(node, x, y, z, m, interact_mask,
                                     f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
    } else {
        #if DEBUG
        printf("No interaction needed, after is_neg check\n");
        #endif
    }
    #endif

    if (node->child_count) {
        #if DEBUG
        printf("Node has children, proceeding with recursion.\n");
        #endif
        #ifdef __AVX2__
        simde__m256d recurse_mask = simde_mm256_andnot_pd(mac_satisfied, mask);

        if (simde_mm256_movemask_pd(recurse_mask) != 0x0) {
        #elif defined(__aarch64__)
        uint64x2_t recurse_mask_bits = vbicq_u64(
            vreinterpretq_u64_f64(mask),
            vreinterpretq_u64_f64(mac_satisfied)
        );
        float64x2_t recurse_mask = vreinterpretq_f64_u64(recurse_mask_bits);

        uint32x2_t tmp = vorr_u32(vget_low_u32(recurse_mask), vget_high_u32(recurse_mask));
        uint32_t result = vget_lane_u32(vorr_u32(tmp, vext_u32(tmp, tmp, 1)), 0);
        #if DEBUG
        print_float64("recurse_mask", recurse_mask);

        #endif

        // Check if any values are negative (equivalent to movemask != 0x0)
        // if (vgetq_lane_u64(vcltq_f64(recurse_mask, vdupq_n_f64(0.0)), 0) ||
        //     vgetq_lane_u64(vcltq_f64(recurse_mask, vdupq_n_f64(0.0)), 1)) {
        if (result!=0){
        #endif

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
    if (!tree || !tree->nodes){
        #if DEBUG
        printf("Tree is NULL or nodes are not initialized.\n");
        #endif
        return;
    }

    #ifdef __AVX2__
    simde__m256d x = simde_mm256_load_pd(&x_array[start_body_idx]);
    simde__m256d y = simde_mm256_load_pd(&y_array[start_body_idx]);
    simde__m256d z = simde_mm256_load_pd(&z_array[start_body_idx]);
    simde__m256d m = simde_mm256_load_pd(&m_array[start_body_idx]);
    #elif defined(__aarch64__)
    float64x2_t x = vld1q_f64(&x_array[start_body_idx]);
    float64x2_t y = vld1q_f64(&y_array[start_body_idx]);
    float64x2_t z = vld1q_f64(&z_array[start_body_idx]);
    float64x2_t m = vld1q_f64(&m_array[start_body_idx]);
    #if DEBUG
    printf("Loading x, y, z, m from index %d\n", start_body_idx);
    print_float64("x", x);
    print_float64("y", y);
    print_float64("z", z);
    print_float64("m", m);
    #endif
    #endif

    #ifdef __AVX2__
    simde__m256d f_x_vec = simde_mm256_load_pd(&f_x[start_body_idx]);
    simde__m256d f_y_vec = simde_mm256_load_pd(&f_y[start_body_idx]);
    simde__m256d f_z_vec = simde_mm256_load_pd(&f_z[start_body_idx]);
    #elif defined(__aarch64__)
    float64x2_t f_x_vec = vld1q_f64(&f_x[start_body_idx]);
    float64x2_t f_y_vec = vld1q_f64(&f_y[start_body_idx]);
    float64x2_t f_z_vec = vld1q_f64(&f_z[start_body_idx]);
    #endif

    // Load pre-calculated trigonometric values
    #ifdef __AVX2__
    simde__m256d sin_phi_vec = simde_mm256_load_pd(&sin_phi_array[start_body_idx]);
    simde__m256d cos_phi_vec = simde_mm256_load_pd(&cos_phi_array[start_body_idx]);
    simde__m256d sin_theta_vec = simde_mm256_load_pd(&sin_theta_array[start_body_idx]);
    simde__m256d cos_theta_vec = simde_mm256_load_pd(&cos_theta_array[start_body_idx]);
    #elif defined(__aarch64__)
    float64x2_t sin_phi_vec = vld1q_f64(&sin_phi_array[start_body_idx]);
    float64x2_t cos_phi_vec = vld1q_f64(&cos_phi_array[start_body_idx]);
    float64x2_t sin_theta_vec = vld1q_f64(&sin_theta_array[start_body_idx]);
    float64x2_t cos_theta_vec = vld1q_f64(&cos_theta_array[start_body_idx]);
    #endif

    // Create initial_active_mask: marks which lanes in the current block correspond to actual particles
    uint64_t mask_elements_int[BLOCK_SIZE];
    int particles_in_this_block = n_total_particles_linearized - start_body_idx;
    for(int k = 0; k < BLOCK_SIZE; ++k) {
        mask_elements_int[k] = (k < particles_in_this_block && k < BLOCK_SIZE) ? UINT64_MAX : 0;
    }

    #ifdef __AVX2__
    simde__m256d initial_active_mask = simde_mm256_castsi256_pd(simde_mm256_load_si256((simde__m256i*)mask_elements_int));
    #elif defined(__aarch64__)
    float64x2_t initial_active_mask = vreinterpretq_f64_u64(vld1q_u64(mask_elements_int));
    #if DEBUG
    print_float64("initial_active_mask", initial_active_mask);
    #endif
    #endif

    recurse_linearized(tree, tree->root_idx, x, y, z, m, initial_active_mask,
                      &f_x_vec, &f_y_vec, &f_z_vec,
                      sin_phi_vec, cos_phi_vec, sin_theta_vec, cos_theta_vec);

    // Store accumulated forces back to the arrays
    #ifdef __AVX2__
    simde_mm256_store_pd(&f_x[start_body_idx], f_x_vec);
    simde_mm256_store_pd(&f_y[start_body_idx], f_y_vec);
    simde_mm256_store_pd(&f_z[start_body_idx], f_z_vec);
    #elif defined(__aarch64__)
    #if DEBUG
    printf("writing back at f_x[%d]:", start_body_idx);
    print_float64("", f_x_vec);
    #endif
    vst1q_f64(&f_x[start_body_idx], f_x_vec);
    vst1q_f64(&f_y[start_body_idx], f_y_vec);
    vst1q_f64(&f_z[start_body_idx], f_z_vec);
    #endif
}

static PolarNode_v6 *new_pnode_v6(void)
{
    return (PolarNode_v6 *)calloc(1, sizeof(PolarNode_v6));
}

static void* aligned_calloc(size_t alignment, size_t size) {
    void* ptr = aligned_alloc(alignment, size);
    if (ptr) {
        memset(ptr, 0, size);
    }
    return ptr;
}

static int quadrant_polar(const PolarNode_v6 *n, double xcomp, double ycomp, double zcomp) {
    // only addition and multiplications
    FLOP(2 + 2 + 1 + 1);
    FLOP(12);
    double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp) + 1e-9;
    FLOP(40);
    double theta = atan2(ycomp, xcomp);
    FLOP(1 + 40);
    double phi = acos(zcomp/r);
    FLOP(1);
    if (theta < 0) theta += 2*PI;

    FLOP(3*2);
    double r_mid = 0.5*(n->r_min + n->r_max);
    double t_mid = 0.5*(n->t_min + n->t_max);
    double p_mid = 0.5*(n->p_min + n->p_max);

    FLOP(3);
    int ri = (r >= r_mid);
    int ti = (theta >= t_mid);
    int pi = (phi >= p_mid);
    return ri*4 + ti*2 + pi;
}

static void quad_polar_bbox(const PolarNode_v6 *n, int q,
                            double *rmin, double *rmax,
                            double *tmin, double *tmax,
                            double *pmin, double *pmax)
{
    FLOP(6);
    double r_mid = 0.5*(n->r_min + n->r_max);
    double t_mid = 0.5*(n->t_min + n->t_max);
    double p_mid = 0.5*(n->p_min + n->p_max);

    if (q < 4) { *rmin = n->r_min; *rmax = r_mid; }
    else       { *rmin = r_mid;    *rmax = n->r_max; }

    if (q % 4 < 2) { *tmin = n->t_min; *tmax = t_mid; }
    else            { *tmin = t_mid;    *tmax = n->t_max; }

    if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
    else            { *pmin = p_mid;    *pmax = n->p_max; }
}

static inline bool is_leaf(PolarNode_v6 *node) {
    return node->is_leaf;
}


static inline double compute_node_actual_size_from_bounds(double r_min_node, double r_max_node,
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


static void polar_insert_v6(PolarNode_v6 *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    FLOP(1);
    if (root->mass == 0.0) {                       /* empty cell → store body      */
        root->mass = m;
        root->com_xcomp = xcomp;
        root->com_ycomp = ycomp;
        root->com_zcomp = zcomp;
        root->body_index = body_idx;
        root->is_leaf = 1;
        return;
    }

    if (is_leaf(root)) {                  /* first subdivision of this leaf node */
        // Current 'root' is a leaf holding a particle. Move this particle to a new child.
        int old_body_index = root->body_index;
        double old_com_x = root->com_xcomp;
        double old_com_y = root->com_ycomp;
        double old_com_z = root->com_zcomp;
        double old_mass = root->mass;

        root->body_index = -1; // 'root' is now an internal node
        root->is_leaf = 0; // Mark as internal node

        int oldq = quadrant_polar(root, old_com_x, old_com_y, old_com_z);
        double rmin_old, rmax_old, tmin_old, tmax_old, pmin_old, pmax_old;
        quad_polar_bbox(root, oldq, &rmin_old, &rmax_old, &tmin_old, &tmax_old, &pmin_old, &pmax_old);

        BYTE(sizeof(PolarNode_v6));
        PolarNode_v6 *c_old = new_pnode_v6();
        c_old->r_min = rmin_old; c_old->r_max = rmax_old;
        c_old->t_min = tmin_old; c_old->t_max = tmax_old;
        c_old->p_min = pmin_old; c_old->p_max = pmax_old;
        double actual_size_c_old = compute_node_actual_size_from_bounds(c_old->r_min, c_old->r_max, c_old->p_min, c_old->p_max, c_old->t_min, c_old->t_max);
        c_old->size_sq = actual_size_c_old * actual_size_c_old; FLOP(1); // Squaring
        root->child[oldq] = c_old;

        polar_insert_v6(c_old, old_com_x, old_com_y, old_com_z, old_mass, old_body_index);
    }

    // 'root' is now treated as an internal node. Insert the new particle.
    int q_new = quadrant_polar(root, xcomp, ycomp, zcomp);
    if (root->child[q_new] == NULL) {
        double rmin_new, rmax_new, tmin_new, tmax_new, pmin_new, pmax_new;
        quad_polar_bbox(root, q_new, &rmin_new, &rmax_new, &tmin_new, &tmax_new, &pmin_new, &pmax_new);

        BYTE(sizeof(PolarNode_v6));
        PolarNode_v6 *c_new = new_pnode_v6();
        c_new->r_min = rmin_new; c_new->r_max = rmax_new;
        c_new->t_min = tmin_new; c_new->t_max = tmax_new;
        c_new->p_min = pmin_new; c_new->p_max = pmax_new;
        c_new->is_leaf = 1; // Mark as leaf node
        double actual_size_c_new = compute_node_actual_size_from_bounds(c_new->r_min, c_new->r_max, c_new->p_min, c_new->p_max, c_new->t_min, c_new->t_max);
        c_new->size_sq = actual_size_c_new * actual_size_c_new; FLOP(1); // Squaring
        root->child[q_new] = c_new;
    }
    polar_insert_v6(root->child[q_new], xcomp, ycomp, zcomp, m, body_idx);

    FLOP(1);
    double M = root->mass + m;
    FLOP(3*4);
    root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
    root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
    root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
    root->mass = M;
    root->body_index = body_idx;
}

// linearize tree by traversing with DFS
static int linearize_tree(PolarNode_v6 *node, double *x_array, double *y_array, double *z_array, double *m_array, int *index_array) {
    if (!node) return 0;

    if (is_leaf(node)){
        #if DEBUG
        //printf("Leaf node found at (%f, %f, %f), mass %f\n", node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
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

void calculate_forces_v11(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {

    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_INIT_APPLE_COUNTER;

    // Reset force calculation accumulators for this run
    force_calculation_cycles_total = 0;
    force_calculation_instructions_total = 0;

    // Setup performance counters
    PERF_COUNTER_SETUP(tree_build);
    PERF_COUNTER_SETUP(tree_traversal);
    PERF_COUNTER_SETUP(memory_setup);
    PERF_COUNTER_SETUP(preprocessing);
    PERF_COUNTER_SETUP(post_processing);

    // =================== MEMORY SETUP PHASE ===================
    PERF_START(memory_setup);
    #endif

    // Allocate root node
    BYTE(sizeof(PolarNode_v6));
    PolarNode_v6 *root = new_pnode_v6();

    FLOP(13);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;
    // Precompute root node's squared size
    double actual_size_root = compute_node_actual_size_from_bounds(root->r_min, root->r_max, root->p_min, root->p_max, root->t_min, root->t_max);
    root->size_sq = actual_size_root * actual_size_root; FLOP(1); // Squaring

    // round up to the nearest multiple of 4, st. we have 32-byte aligned arrays
    size_t array_size_elements = ((n_bodies + ALIGNMENT/sizeof(double) - 1) / (ALIGNMENT/sizeof(double))) * (ALIGNMENT/sizeof(double));
    size_t array_size_bytes = array_size_elements * sizeof(double);

    BYTE(4*array_size_bytes);
    double *x_array = (double *)aligned_alloc(ALIGNMENT, array_size_bytes);
    double *y_array = (double *)aligned_alloc(ALIGNMENT, array_size_bytes);
    double *z_array = (double *)aligned_alloc(ALIGNMENT, array_size_bytes);
    double *m_array = (double *)aligned_alloc(ALIGNMENT, array_size_bytes);
    BYTE(sizeof(int) * n_bodies);
    int *index_array = (int *)malloc(sizeof(int) * n_bodies);
    // #if DEBUG
    // printf("Array size elemnts: %zu \n", array_size_elements);
    // printf("Allocated arrays of size %zu bytes each.\n", array_size_bytes);
    // printf("index_array: %p\n", index_array);
    // #endif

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
    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_STOP(memory_setup);

    // =================== TREE BUILDING PHASE ===================
    PERF_START(tree_build);
    #endif

    // build the tree
    for (int i = 0; i < n_bodies; ++i) {
        #ifdef DEBUG
            // printf("Inserting body %d, x:%f, y:%f, z:%f\n", i, bodies[i].x, bodies[i].y, bodies[i].z);
        #endif
        polar_insert_v6(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // linearize the tree
    int count = linearize_tree(root, x_array, y_array, z_array, m_array, index_array);

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        //printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
    }
    #endif

    // Create linearized tree
    LinearizedTree linear_tree;
    linearize_tree_bfs(root, &linear_tree);

    // free the original tree
    free_tree_v6(root);

    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_STOP(tree_build);

    // =================== PREPROCESSING PHASE ===================
    PERF_START(preprocessing);
    #endif

    // Pre-calculate trigonometric factors for each particle
    BYTE(array_size_bytes * 4);
    double *sin_phi_array = (double *)aligned_alloc(32, array_size_bytes);
    double *cos_phi_array = (double *)aligned_alloc(32, array_size_bytes);
    double *sin_theta_array = (double *)aligned_alloc(32, array_size_bytes);
    double *cos_theta_array = (double *)aligned_alloc(32, array_size_bytes);

    const simde__m256d eps = simde_mm256_set1_pd(1e-9);
    const simde__m256d one = simde_mm256_set1_pd(1.0);

    int i = 0;
    int limit_unrolled = count - (count % (BLOCK_SIZE * PRECOMPUTE_UNROLL_FACTOR));

    for (i = 0; i < limit_unrolled; i += 4*PRECOMPUTE_UNROLL_FACTOR) {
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

    for (; i < count; i+=4){
        LOAD_VECTORS(0)
        COMPUTE_R_SQUARED(0)
        COMPUTE_SQRT(0)
        COMPUTE_INVERSE(0)
        COMPUTE_TRIG(0)
        STORE_RESULTS(0)
    }

    // Temporary arrays for force calculation
    BYTE(array_size_bytes * 3);
    double *temp_fr = (double *)aligned_calloc(32, array_size_bytes);
    double *temp_fphi = (double *)aligned_calloc(32, array_size_bytes);
    double *temp_ftheta = (double *)aligned_calloc(32, array_size_bytes);

    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_STOP(preprocessing);

    // =================== TREE TRAVERSAL PHASE ===================
    PERF_START(tree_traversal);
    #endif
    //TODO: go through all
    for (int i = 0; i < count; i+=BLOCK_SIZE) {
        traverse_packed_linearized(&linear_tree, i, count,
                                    x_array, y_array, z_array, m_array,
                                    temp_fr, temp_fphi, temp_ftheta,
                                    sin_phi_array, cos_phi_array, sin_theta_array, cos_theta_array);
    }
    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_STOP(tree_traversal);
    PERF_START(post_processing);
    #endif



    // =================== CLEANUP ===================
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

    #ifdef MICRO_PERFORMANCE_METRICS
    PERF_STOP(post_processing);
    // =================== PRINT PERFORMANCE METRICS ===================
    printf("=== BH_V11 Performance Metrics ===\n");

    long total_cycles = PERF_GET_CYCLES(memory_setup) + PERF_GET_CYCLES(tree_build) +
                       PERF_GET_CYCLES(preprocessing) + PERF_GET_CYCLES(tree_traversal) +
                       PERF_GET_CYCLES(post_processing);
    long total_instructions = PERF_GET_INSTRUCTIONS(memory_setup) + PERF_GET_INSTRUCTIONS(tree_build) +
                             PERF_GET_INSTRUCTIONS(preprocessing) + PERF_GET_INSTRUCTIONS(tree_traversal) +
                             PERF_GET_INSTRUCTIONS(post_processing);

    double memory_cycles_pct = (double)PERF_GET_CYCLES(memory_setup) / total_cycles * 100.0;
    double build_cycles_pct = (double)PERF_GET_CYCLES(tree_build) / total_cycles * 100.0;
    double preproc_cycles_pct = (double)PERF_GET_CYCLES(preprocessing) / total_cycles * 100.0;
    double traversal_cycles_pct = (double)PERF_GET_CYCLES(tree_traversal) / total_cycles * 100.0;
    double postproc_cycles_pct = (double)PERF_GET_CYCLES(post_processing) / total_cycles * 100.0;

    double memory_instr_pct = (double)PERF_GET_INSTRUCTIONS(memory_setup) / total_instructions * 100.0;
    double build_instr_pct = (double)PERF_GET_INSTRUCTIONS(tree_build) / total_instructions * 100.0;
    double preproc_instr_pct = (double)PERF_GET_INSTRUCTIONS(preprocessing) / total_instructions * 100.0;
    double traversal_instr_pct = (double)PERF_GET_INSTRUCTIONS(tree_traversal) / total_instructions * 100.0;
    double postproc_instr_pct = (double)PERF_GET_INSTRUCTIONS(post_processing) / total_instructions * 100.0;

    // Calculate force calculation percentage relative to tree traversal
    double force_calc_cycles_wrt_traversal = PERF_GET_CYCLES(tree_traversal) > 0 ?
        (double)force_calculation_cycles_total / PERF_GET_CYCLES(tree_traversal) * 100.0 : 0.0;
    double force_calc_instr_wrt_traversal = PERF_GET_INSTRUCTIONS(tree_traversal) > 0 ?
        (double)force_calculation_instructions_total / PERF_GET_INSTRUCTIONS(tree_traversal) * 100.0 : 0.0;

    printf("Memory Setup     - Cycles: %ld (%.1f%%), Instructions: %ld (%.1f%%)\n",
           PERF_GET_CYCLES(memory_setup), memory_cycles_pct, PERF_GET_INSTRUCTIONS(memory_setup), memory_instr_pct);
    printf("Tree Building    - Cycles: %ld (%.1f%%), Instructions: %ld (%.1f%%)\n",
           PERF_GET_CYCLES(tree_build), build_cycles_pct, PERF_GET_INSTRUCTIONS(tree_build), build_instr_pct);
    printf("Preprocessing    - Cycles: %ld (%.1f%%), Instructions: %ld (%.1f%%)\n",
           PERF_GET_CYCLES(preprocessing), preproc_cycles_pct, PERF_GET_INSTRUCTIONS(preprocessing), preproc_instr_pct);
    printf("Tree Traversal   - Cycles: %ld (%.1f%%), Instructions: %ld (%.1f%%)\n",
           PERF_GET_CYCLES(tree_traversal), traversal_cycles_pct, PERF_GET_INSTRUCTIONS(tree_traversal), traversal_instr_pct);
    printf("  Force Calc     - Cycles: %ld (%.1f%% of traversal), Instructions: %ld (%.1f%% of traversal)\n",
           force_calculation_cycles_total, force_calc_cycles_wrt_traversal,
           force_calculation_instructions_total, force_calc_instr_wrt_traversal);
    printf("Post Processing  - Cycles: %ld (%.1f%%), Instructions: %ld (%.1f%%)\n",
              PERF_GET_CYCLES(post_processing), postproc_cycles_pct, PERF_GET_INSTRUCTIONS(post_processing), postproc_instr_pct);

    printf("Total           - Cycles: %ld, Instructions: %ld\n", total_cycles, total_instructions);
    printf("===================================\n");
    #endif


    #if DEBUG
    printf("Final forces (first 10, original order):\n");
    for (int i = 0; i < 10 && i < n_bodies; i++) {
        printf("Body %d: fr: %.10e, fphi: %.10e, ftheta: %.10e\n", i, fr[i], fphi[i], ftheta[i]);

    }
    #endif

}
