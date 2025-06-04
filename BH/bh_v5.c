#include "bh.h"
#include "bh_v3.h"
#include "bh_v5.h"
#include "body.h"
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

#define DEBUG 0
#define THETA2 0.25

#define LOAD_VECTORS(offset) \
    const simde__m256d x_##offset = simde_mm256_loadu_pd(&x_array[i + (offset)]); \
    const simde__m256d y_##offset = simde_mm256_loadu_pd(&y_array[i + (offset)]); \
    const simde__m256d z_##offset = simde_mm256_loadu_pd(&z_array[i + (offset)]);

#define COMPUTE_R_SQUARED(offset) \
    const simde__m256d r_xy_sq_angle_##offset = simde_mm256_fmadd_pd(y_##offset, y_##offset, simde_mm256_fmadd_pd(x_##offset, x_##offset, eps)); \
    const simde__m256d r1_sq_angle_##offset = simde_mm256_fmadd_pd(z_##offset, z_##offset, r_xy_sq_angle_##offset);

#define COMPUTE_SQRT(offset) \
    const simde__m256d r_xy_angle_##offset = simde_mm256_sqrt_pd(r_xy_sq_angle_##offset); \
    const simde__m256d r1_angle_##offset = simde_mm256_sqrt_pd(r1_sq_angle_##offset);

#define COMPUTE_INVERSE(offset) \
    const simde__m256d inv_r_xy_angle_##offset = simde_mm256_div_pd(one, r_xy_angle_##offset); \
    const simde__m256d inv_r1_angle_##offset = simde_mm256_div_pd(one, r1_angle_##offset);

#define COMPUTE_TRIG(offset) \
    const simde__m256d cos_phi_##offset = simde_mm256_mul_pd(x_##offset, inv_r_xy_angle_##offset); \
    const simde__m256d sin_phi_##offset = simde_mm256_mul_pd(y_##offset, inv_r_xy_angle_##offset); \
    const simde__m256d cos_theta_##offset = simde_mm256_mul_pd(z_##offset, inv_r1_angle_##offset); \
    const simde__m256d sin_theta_##offset = simde_mm256_mul_pd(r_xy_angle_##offset, inv_r1_angle_##offset);

#define STORE_RESULTS(offset) \
    simde_mm256_storeu_pd(&sin_phi_array[i + (offset)], sin_phi_##offset); \
    simde_mm256_storeu_pd(&cos_phi_array[i + (offset)], cos_phi_##offset); \
    simde_mm256_storeu_pd(&sin_theta_array[i + (offset)], sin_theta_##offset); \
    simde_mm256_storeu_pd(&cos_theta_array[i + (offset)], cos_theta_##offset);

    #if PRECOMPUTE_UNROLL_FACTOR == 4
        #define UNROLL_LIST \
            X(0) \
            X(1) \
            X(2) \
            X(3)
    #elif PRECOMPUTE_UNROLL_FACTOR == 8
        #define UNROLL_LIST \
            X(0) \
            X(1) \
            X(2) \
            X(3) \
            X(4) \
            X(5) \
            X(6) \
            X(7)
    #elif PRECOMPUTE_UNROLL_FACTOR == 2
        #define UNROLL_LIST \
            X(0) \
            X(1)
    #else
        #define UNROLL_LIST \
            X(0) \
            X(1) \
            X(2) \
            X(3)
    #endif


static void arena_init(Arena *a, size_t size) {
      a->memory = (char*)malloc(size);
      if (!a->memory) {
            fprintf(stderr, "Failed to allocate memory for arena.\n");
            exit(EXIT_FAILURE);
      }
      a->total_size = size;
      a->offset = 0;
}

static void arena_free(Arena *a) {
      free(a->memory);
      a->memory = NULL;
      a->total_size = 0;
      a->offset = 0;
}

static void arena_reset(Arena *a) {
      a->offset = 0;
}

static void* arena_alloc(Arena *a, size_t size) {
      // Align the offset to the next multiple of 8
      size_t aligned_offset = (a->offset + 7) & ~7;

      if (aligned_offset + size > a->total_size) {
            fprintf(stderr, "Arena out of memory! Requested %zu, available %zu.\n", size, a->total_size - a->offset);
            exit(EXIT_FAILURE);
      }

      void *ptr = a->memory + aligned_offset;
      a->offset = aligned_offset + size;

      memset(ptr, 0, size);

      return ptr;
}

static PolarNode *new_pnode_arena(Arena *a) {
      return (PolarNode *)arena_alloc(a, sizeof(PolarNode));
}

static int quadrant_polar(const PolarNode *n, double xcomp, double ycomp, double zcomp)
{
      // only addition and multiplications
      FLOP(18);

      FLOP(12);
      double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp) + 1e-9;
      FLOP(40);
      double theta = atan2(ycomp, xcomp);
      FLOP(40);
      double phi = acos(zcomp/r);
      if (theta < 0) theta += 2*PI;

      double r_mid = 0.5*(n->r_min + n->r_max);
      double t_mid = 0.5*(n->t_min + n->t_max);
      double p_mid = 0.5*(n->p_min + n->p_max);

      int ri = (r >= r_mid);
      int ti = (theta >= t_mid);
      int pi = (phi >= p_mid);
      return ri*4 + ti*2 + pi;
}

static void quad_polar_bbox(const PolarNode *n, int q,
                                          double *rmin, double *rmax,
                                          double *tmin, double *tmax,
                                          double *pmin, double *pmax)
{
      FLOP(6);
      double r_mid = 0.5*(n->r_min + n->r_max);
      double t_mid = 0.5*(n->t_min + n->t_max);
      double p_mid = 0.5*(n->p_min + n->p_max);

      if (q < 4) { *rmin = n->r_min; *rmax = r_mid; }
      else          { *rmin = r_mid;      *rmax = n->r_max; }

      if (q % 4 < 2) { *tmin = n->t_min; *tmax = t_mid; }
      else                  { *tmin = t_mid;      *tmax = n->t_max; }

      if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
      else                  { *pmin = p_mid;      *pmax = n->p_max; }
}

static void polar_insert_arena(Arena *arena, PolarNode *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
      FLOP(0);
      if (root->mass == 0.0) {                                  /* empty cell → store body         */
            root->mass = m;
            root->com_xcomp = xcomp;
            root->com_ycomp = ycomp;
            root->com_zcomp = zcomp;
            root->body_index = body_idx;
            return;
      }

      if (root->child[0] == NULL
            && root->child[1] == NULL
            && root->child[2] == NULL
            && root->child[3] == NULL
            && root->child[4] == NULL
            && root->child[5] == NULL
            && root->child[6] == NULL
            && root->child[7] == NULL) {                           /* first subdivision                  */
            int old_body_index = root->body_index;
            root->body_index = -1;
            int oldq = quadrant_polar(root, root->com_xcomp, root->com_ycomp, root->com_zcomp);
            double rmin, rmax, tmin, tmax, pmin, pmax;
            quad_polar_bbox(root, oldq, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);

            // Allocate a new PolarNode from the arena
            PolarNode *c = new_pnode_arena(arena);

            c->r_min = rmin; c->r_max = rmax;
            c->t_min = tmin; c->t_max = tmax;
            c->p_min = pmin; c->p_max = pmax;
            root->child[oldq] = c;

            polar_insert_arena(arena, c, root->com_xcomp, root->com_ycomp, root->com_zcomp, root->mass, old_body_index);
      }

      int q = quadrant_polar(root, xcomp, ycomp, zcomp);
      if (root->child[q] == NULL) {
            double rmin, rmax, tmin, tmax, pmin, pmax;
            quad_polar_bbox(root, q, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);

            // Allocate a new PolarNode from the arena
            PolarNode *c = new_pnode_arena(arena);

            c->r_min = rmin; c->r_max = rmax;
            c->t_min = tmin; c->t_max = tmax;
            c->p_min = pmin; c->p_max = pmax;
            root->child[q] = c;
      }
      polar_insert_arena(arena, root->child[q], xcomp, ycomp, zcomp, m, body_idx);

      double M = root->mass + m;
      root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
      root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
      root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
      root->mass = M;
      root->body_index = body_idx;
}

static void print_m256d(const char* name, simde__m256d vec) {
      double data[4];
      simde_mm256_storeu_pd(data, vec); // Store the vector data into an array

      printf("%s: [%.2f, %.2f, %.2f, %.2f]\n",
                 name, data[0], data[1], data[2], data[3]);
}

#define BLOCK_SIZE 16      //should be multiple of 4 (or vector size of platform)
#define PRECOMPUTE_UNROLL_FACTOR 8 // Unroll factor for precomputation of sin/cos values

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

      const simde__m256d dx = simde_mm256_sub_pd(node_x, x);
      const simde__m256d dy = simde_mm256_sub_pd(node_y, y);
      const simde__m256d dz = simde_mm256_sub_pd(node_z, z);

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

static void polar_force_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z,
                                                   simde__m256d particle_masses, simde__m256d mask,
                                                   simde__m256d *f_r_accum, simde__m256d *f_phi_accum, simde__m256d *f_theta_accum,
                                                   simde__m256d sin_phi, simde__m256d cos_phi,
                                                   simde__m256d sin_theta, simde__m256d cos_theta) {

      double node_mass_scalar = node->mass;
      if (node_mass_scalar == 0.0) {
            return;
      }

      // Setup Constants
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


static void recurse(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z, simde__m256d m, simde__m256d mask,
                              simde__m256d *f_x, simde__m256d *f_y, simde__m256d *f_z,
                              simde__m256d sin_phi, simde__m256d cos_phi, simde__m256d sin_theta, simde__m256d cos_theta){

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
            polar_force_packed(node, x, y, z, m, condition, f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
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
                        recurse(node->child[i], x, y, z, m, condition, f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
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
      polar_force_packed(node, x, y, z, m, condition, f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
      #if DEBUG
      print_m256d("after: f_x", *f_x);
      #endif
      for (int i = 0; i < 8; ++i) {
            if (node->child[i]) {
                  recurse(node->child[i], x, y, z, m, condition, f_x, f_y, f_z, sin_phi, cos_phi, sin_theta, cos_theta);
            }
      }
      return;

}


static void traverse_packed(PolarNode *node, int start_body_idx,
                                          double *x_array, double *y_array, double *z_array, double *m_array,
                                          double *f_x, double *f_y, double *f_z,
                                          double *sin_phi_array, double *cos_phi_array,
                                          double *sin_theta_array, double *cos_theta_array){
      if (!node) return;

      simde__m256d x = simde_mm256_loadu_pd(&x_array[start_body_idx]);
      simde__m256d y = simde_mm256_loadu_pd(&y_array[start_body_idx]);
      simde__m256d z = simde_mm256_loadu_pd(&z_array[start_body_idx]);
      simde__m256d m = simde_mm256_loadu_pd(&m_array[start_body_idx]);

      simde__m256d f_x_vec = simde_mm256_loadu_pd(&f_x[start_body_idx]);
      simde__m256d f_y_vec = simde_mm256_loadu_pd(&f_y[start_body_idx]);
      simde__m256d f_z_vec = simde_mm256_loadu_pd(&f_z[start_body_idx]);

      // Load pre-calculated trigonometric values
      simde__m256d sin_phi_vec = simde_mm256_loadu_pd(&sin_phi_array[start_body_idx]);
      simde__m256d cos_phi_vec = simde_mm256_loadu_pd(&cos_phi_array[start_body_idx]);
      simde__m256d sin_theta_vec = simde_mm256_loadu_pd(&sin_theta_array[start_body_idx]);
      simde__m256d cos_theta_vec = simde_mm256_loadu_pd(&cos_theta_array[start_body_idx]);

      simde__m256d empty_mask = simde_mm256_setzero_pd();

      recurse(node, x, y, z, m, empty_mask, &f_x_vec, &f_y_vec, &f_z_vec,
                  sin_phi_vec, cos_phi_vec, sin_theta_vec, cos_theta_vec);

}


void calculate_forces_v5(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {
    // Initialize the arena
    size_t arena_size = n_bodies * sizeof(PolarNode) * 4;
    Arena arena;
    arena_init(&arena, arena_size);

    // Allocate root node
    PolarNode *root = new_pnode_arena(&arena);

    FLOP(2);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;

    // build the tree
    for (int i = 0; i < n_bodies; ++i) {
        #ifdef DEBUG
                // printf("Inserting body %d, x:%f, y:%f, z:%f\n", i, bodies[i].x, bodies[i].y, bodies[i].z);
        #endif
        polar_insert_arena(&arena, root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // linearize the tree
    double *x_array = (double *)malloc(sizeof(double) * n_bodies);
    double *y_array = (double *)malloc(sizeof(double) * n_bodies);
    double *z_array = (double *)malloc(sizeof(double) * n_bodies);
    double *m_array = (double *)malloc(sizeof(double) * n_bodies);
    int *index_array = (int *)malloc(sizeof(int) * n_bodies);

    int count = linearize_tree(root, x_array, y_array, z_array, m_array, index_array);

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f\n", i, x_array[i], y_array[i], z_array[i], m_array[i]);
    }
    #endif

    // Pre-calculate trigonometric factors for each particle
    double *sin_phi_array = (double *)malloc(sizeof(double) * n_bodies);
    double *cos_phi_array = (double *)malloc(sizeof(double) * n_bodies);
    double *sin_theta_array = (double *)malloc(sizeof(double) * n_bodies);
    double *cos_theta_array = (double *)malloc(sizeof(double) * n_bodies);

    const simde__m256d eps = simde_mm256_set1_pd(1e-9);
    const simde__m256d one = simde_mm256_set1_pd(1.0);

    int i = 0;
    for (; i < count; i += BLOCK_SIZE*PRECOMPUTE_UNROLL_FACTOR) {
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

    // compute last block if count is not a multiple of BLOCK_SIZE
    // for (;i<count; i++) {
    //     sin_phi_array[i] = sin(y_array[i] / sqrt(x_array[i]*x_array[i] + y_array[i]*y_array[i] + z_array[i]*z_array[i]) + eps);
    //     cos_phi_array[i] = cos(x_array[i] / sqrt(x_array[i]*x_array[i] + y_array[i]*y_array[i] + z_array[i]*z_array[i]) + eps);
    //     sin_theta_array[i] = sin(z_array[i] / sqrt(x_array[i]*x_array[i] + y_array[i]*y_array[i] + z_array[i]*z_array[i]) + eps);
    //     cos_theta_array[i] = cos(sqrt(x_array[i]*x_array[i] + y_array[i]*y_array[i]) / sqrt(x_array[i]*x_array[i] + y_array[i]*y_array[i] + z_array[i]*z_array[i]) + eps);
    // }

    // calculate forces using the tree
    for (int i = 0; i < count; i+=BLOCK_SIZE) {
        traverse_packed(root, i, x_array, y_array, z_array, m_array, fr, fphi, ftheta,
                                sin_phi_array, cos_phi_array, sin_theta_array, cos_theta_array);
    }

    arena_free(&arena);

    free(x_array);
    free(y_array);
    free(z_array);
    free(m_array);
    free(index_array);
    free(sin_phi_array);
    free(cos_phi_array);
    free(sin_theta_array);
    free(cos_theta_array);
}
