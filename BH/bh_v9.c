#include "bh.h"
#include "bh_v9.h"
#include "body.h"
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"
#include "byte_counter.h"
#include <string.h>



typedef struct {
    char *memory;
    size_t total_size;
    size_t offset;
} Arena;


typedef struct PolarNode_v6 {
    double mass;
    double com_xcomp, com_ycomp, com_zcomp;
    double size_sq;
    struct PolarNode_v6 *child[8];
    uint32_t body_index; // 2^32 should be enoug bodies
    uint8_t is_leaf; // 1 if leaf, 0 if internal node
    double r_min, r_max;
    // next cache line on Apple Silicon
    double t_min, t_max;
    double p_min, p_max;
} PolarNode_v6; // << Use this name internally in bh_v6.c

static void free_tree_v6(PolarNode_v6 *node) {
    if (!node) return;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            free_tree_v6(node->child[i]);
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


#define BLOCK_SIZE 4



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

    linear_tree->nodes = aligned_alloc(32, total_nodes * sizeof(LinearNode));
    linear_tree->child_indices = malloc(total_children * sizeof(uint32_t));
    linear_tree->node_count = total_nodes;
    linear_tree->child_array_size = total_children;

    if (!linear_tree->nodes || (total_children > 0 && !linear_tree->child_indices)) {
        fprintf(stderr, "Failed to allocate linearized tree memory\n");
        free_linearized_tree(linear_tree);
        return INVALID_NODE_IDX;
    }

    typedef struct { PolarNode_v6 *orig; uint32_t linear_idx; } QueueEntry;
    QueueEntry *queue = malloc(total_nodes * sizeof(QueueEntry));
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

static void polar_force_scalar(const LinearNode *node,
                               double x, double y, double z,
                               double particle_mass,
                               double *f_r_accum, double *f_phi_accum, double *f_theta_accum,
                               double sin_phi, double cos_phi,
                               double sin_theta, double cos_theta) {

    double node_mass_scalar = node->mass;
    FLOP(1);
    if (node_mass_scalar == 0.0) return;

    FLOP(1);
    const double G_node_mass = G * node_mass_scalar;

    const double eps = 1e-9;

    FLOP(3);
    const double dx = node->com_xcomp - x;
    const double dy = node->com_ycomp - y;
    const double dz = node->com_zcomp - z;

    FLOP(5);
    const double r_sq_geom = dx * dx + dy * dy + dz * dz;

    FLOP(1 + 1 + 12 + 1);
    const double r_sq_force = r_sq_geom + eps;
    const double inv_r_force_sq = 1.0 / r_sq_force;
    const double inv_r_force = sqrt(inv_r_force_sq);
    const double inv_r_force_cubed = inv_r_force * inv_r_force_sq;

    FLOP(2);
    const double common_force_factor = G_node_mass * particle_mass * inv_r_force_cubed;

    FLOP(3);
    const double force_x_cart = common_force_factor * dx;
    const double force_y_cart = common_force_factor * dy;
    const double force_z_cart = common_force_factor * dz;

    FLOP(12);
    const double Fxy_proj = force_y_cart * sin_phi + force_x_cart * cos_phi;
    const double force_r = Fxy_proj * sin_theta + force_z_cart * cos_theta;
    const double force_phi = force_y_cart * cos_phi - force_x_cart * sin_phi;
    const double force_theta = Fxy_proj * cos_theta - force_z_cart * sin_theta;

    FLOP(3);
    *f_r_accum += force_r;
    *f_phi_accum += force_phi;
    *f_theta_accum += force_theta;
    BYTE(6 * sizeof(double));
}

// Optimized recursive traversal using linearized tree
static void recurse_scalar(const LinearizedTree *tree, uint32_t node_idx,
                           double x, double y, double z, double m,
                           double *f_r_accum, double *f_phi_accum, double *f_theta_accum,
                           double sin_phi, double cos_phi,
                           double sin_theta, double cos_theta) {

    if (node_idx == INVALID_NODE_IDX) {
        return;
    }

    BYTE(sizeof(LinearNode));
    const LinearNode *node = &tree->nodes[node_idx];

    // Fast MAC test using precomputed squared size
    FLOP(3);
    double dx = node->com_xcomp - x;
    double dy = node->com_ycomp - y;
    double dz = node->com_zcomp - z;

    FLOP(5);
    double distance2 = dx * dx + dy * dy + dz * dz;

    FLOP(1);
    bool mac_satisfied = (node->size_sq < THETA2 * distance2);
    if (mac_satisfied || node->child_count == 0) {
        polar_force_scalar(node, x, y, z, m,
                           f_r_accum, f_phi_accum, f_theta_accum,
                           sin_phi, cos_phi, sin_theta, cos_theta);
    } else {
        uint32_t child_start = node->child_start;
        BYTE(node->child_count * sizeof(uint32_t));
        for (uint8_t i = 0; i < node->child_count; i++) {
            uint32_t child_idx = tree->child_indices[child_start + i];
            __builtin_prefetch(&tree->nodes[child_idx], 0, 3);
        }

        for (uint8_t i = 0; i < node->child_count; i++) {
            uint32_t child_idx = tree->child_indices[child_start + i];
            recurse_scalar(tree, child_idx, x, y, z, m,
                           f_r_accum, f_phi_accum, f_theta_accum,
                           sin_phi, cos_phi, sin_theta, cos_theta);
        }
    }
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


static void polar_insert_v6(PolarNode_v6 *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    BYTE(sizeof(PolarNode_v6));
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
    BYTE(8 * sizeof(double));
}

// linearize tree by traversing with DFS
static int linearize_tree(PolarNode_v6 *node, double *x_array, double *y_array, double *z_array, double *m_array, int *index_array) {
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

void calculate_forces_v9(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {

    // Allocate root node
    PolarNode_v6 *root = new_pnode_v6();

    FLOP(13);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;
    // Precompute root node's squared size
    double actual_size_root = compute_node_actual_size_from_bounds(root->r_min, root->r_max, root->p_min, root->p_max, root->t_min, root->t_max);
    root->size_sq = actual_size_root * actual_size_root; FLOP(1); // Squaring

    // build the tree
    for (int i = 0; i < n_bodies; ++i) {
        BYTE(sizeof(Body_cartesian));
        #ifdef DEBUG
            // printf("Inserting body %d, x:%f, y:%f, z:%f\n", i, bodies[i].x, bodies[i].y, bodies[i].z);
        #endif
        polar_insert_v6(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // linearize the tree
    // round up to the nearest multiple of BLOCK_SIZE
    size_t array_size_elements = ((n_bodies + BLOCK_SIZE - 1) / BLOCK_SIZE) * BLOCK_SIZE;
    size_t array_size_bytes = array_size_elements * sizeof(double);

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

    #if DEBUG
    printf("count: %d\n", count);
    // print the linearized arrays
    for (int i = 0; i < count; ++i) {
        printf("Body %d: (%f, %f, %f), mass %f, original index %d\n", i, x_array[i], y_array[i], z_array[i], m_array[i], index_array[i]);
    }
    #endif

    // Pre-calculate trigonometric factors for each particle
    double *sin_phi_array = (double *)aligned_alloc(32, array_size_bytes);
    double *cos_phi_array = (double *)aligned_alloc(32, array_size_bytes);
    double *sin_theta_array = (double *)aligned_alloc(32, array_size_bytes);
    double *cos_theta_array = (double *)aligned_alloc(32, array_size_bytes);


    const double eps = 1e-9;
    for (int i = 0; i < count; i++) {
        BYTE(3 * sizeof(double));
        const double x = x_array[i];
        const double y = y_array[i];
        const double z = z_array[i];

        FLOP(4);
        const double r_xy_sq_angle = x * x + y * y + eps;
        FLOP(2);
        const double r1_sq_angle = z * z + r_xy_sq_angle;

        FLOP(12);
        const double r_xy_angle = sqrt(r_xy_sq_angle);
        FLOP(12);
        const double r1_angle = sqrt(r1_sq_angle);

        FLOP(1);
        const double inv_r_xy_angle = 1.0 / r_xy_angle;
        FLOP(1);
        const double inv_r1_angle = 1.0 / r1_angle;

        FLOP(4);
        cos_phi_array[i] = x * inv_r_xy_angle;
        sin_phi_array[i] = y * inv_r_xy_angle;
        cos_theta_array[i] = z * inv_r1_angle;
        sin_theta_array[i] = r_xy_angle * inv_r1_angle;
        BYTE(4 * sizeof(double));
    }

    // Temporary arrays for force calculation
    double *temp_fr = (double *)aligned_calloc(32, array_size_bytes);
    double *temp_fphi = (double *)aligned_calloc(32, array_size_bytes);
    double *temp_ftheta = (double *)aligned_calloc(32, array_size_bytes);

    // Create linearized tree
    LinearizedTree linear_tree;
    linearize_tree_bfs(root, &linear_tree);

    // free the original tree
    free_tree_v6(root);

    for (int i = 0; i < count; i++) {
        BYTE(8 * sizeof(double));
        recurse_scalar(&linear_tree, linear_tree.root_idx,
                       x_array[i], y_array[i], z_array[i], m_array[i],
                       &temp_fr[i], &temp_fphi[i], &temp_ftheta[i],
                       sin_phi_array[i], cos_phi_array[i], sin_theta_array[i], cos_theta_array[i]);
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
            BYTE(sizeof(int) + 3 * sizeof(double));
            int original_idx = index_array[i];
            if (original_idx >= 0 && original_idx < n_bodies) { // Bounds check
                BYTE(3 * sizeof(double));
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
