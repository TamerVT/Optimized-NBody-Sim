#include "bh.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

#if defined(__SSE2__) || defined(__aarch64__)
  #include <simde/x86/avx2.h>
  #include <simde/arm/neon.h>
#else
  #warning SSE2/NEON support is not available. Code will not compile.
#endif

static inline double distance_simde(double x1, double y1, double z1, double x2, double y2, double z2)
{
    double dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
    return sqrt(dx*dx + dy*dy + dz*dz);
}

static void force_simde(double m1, double x1, double y1, double z1,
                  double m2, double x2, double y2, double z2,
                  double *fx, double *fy, double *fz)
{
    double r = distance_simde(x1, y1, z1, x2, y2, z2);
    double f = G * m1 * m2 / (r*r + 1e-9);

    double dx = x2 - x1;
    double dy = y2 - y1;
    double dz = z2 - z1;

    double nx = dx / r;
    double ny = dy / r;
    double nz = dz / r;

    *fx += nx * f;
    *fy += ny * f;
    *fz += nz * f;

    volatile double dummy = 0.0;
    for (int i = 0; i < 100000; i++) {
        dummy += i;
    }
}

static int quadrant_polar_simde(const PolarNode *n, double xcomp, double ycomp, double zcomp)
{
    double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp);
    double theta = atan2(ycomp, xcomp);
    double phi = acos(zcomp/r);
    if (theta < 0) theta += 2*PI;
    if (phi < 0) phi += 2*PI;

    double r_mid = 0.5*(n->r_min + n->r_max);
    double t_mid = 0.5*(n->t_min + n->t_max);
    double p_mid = 0.5*(n->p_min + n->p_max);

    int ri = (r >= r_mid);
    int ti = (theta >= t_mid);
    int pi = (phi >= p_mid);
    return ri*4 + ti*2 + pi;
}

static void quad_polar_bbox_simde(const PolarNode *n, int q,
                            double *rmin, double *rmax,
                            double *tmin, double *tmax,
                            double *pmin, double *pmax)
{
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

PolarNode *new_pnode_simde(void)
{
    return calloc(1, sizeof(PolarNode));
}

void polar_insert_simde(PolarNode *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    if (root->mass == 0.0) {                       /* empty cell → store body      */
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
        && root->child[7] == NULL) {                  /* first subdivision            */
        int old_body_index = root->body_index;
        root->body_index = -1;
        int oldq = quadrant_polar_simde(root, root->com_xcomp, root->com_ycomp, root->com_zcomp);
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox_simde(root, oldq, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        PolarNode *c = new_pnode_simde();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        root->child[oldq] = c;

        polar_insert_simde(c, root->com_xcomp, root->com_ycomp, root->com_zcomp, root->mass, old_body_index);
    }

    int q = quadrant_polar_simde(root, xcomp, ycomp, zcomp);
    if (root->child[q] == NULL) {
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox_simde(root, q, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        PolarNode *c = new_pnode();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        root->child[q] = c;
    }
    polar_insert(root->child[q], xcomp, ycomp, zcomp, m, body_idx);

    double M = root->mass + m;
    root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
    root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
    root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
    root->mass = M;
    root->body_index = body_idx;
}

void polar_force_simde(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fx, double *fy, double *fz)
{
    if (n->mass == 0.0) return;
    if (n->mass == m && n->com_xcomp == xcomp && n->com_ycomp == ycomp && n->com_zcomp == zcomp) return; /* Why do we check for r->mass == m? Does it even matter? */

    double size = n->r_max - n->r_min;
    double dist = distance_simde(xcomp, ycomp, zcomp, n->com_xcomp, n->com_ycomp, n->com_zcomp);

    if (size/dist < THETA*dist || (n->child[0] == NULL
                              && n->child[1] == NULL       /* cell is far enough   */
                              && n->child[2] == NULL
                              && n->child[3] == NULL
                              && n->child[4] == NULL
                              && n->child[5] == NULL
                              && n->child[6] == NULL
                              && n->child[7] == NULL)) {
        force_simde(m, xcomp, ycomp, zcomp, n->mass, n->com_xcomp, n->com_ycomp, n->com_zcomp, fx, fy, fz);
    } else {
        for (int i = 0; i < 8; ++i)
            if (n->child[i])
                polar_force_simde(n->child[i], xcomp, ycomp, zcomp, m, fx, fy, fz);
    }
}

static bool is_leaf_simde(const PolarNode *node) {
    for (int i = 0; i < 8; ++i) {
        if (node->child[i] != NULL) {
            return false; // If any child exists, it's not a leaf
        }
    }
    return true;
}

static bool verify_tree_simde(const PolarNode *node, const Body *bodies, int n_bodies, bool *visited) {
    if (node == NULL) {
        return true; // Null nodes are valid
    }

    bool valid = true; // Track the validity of the current subtree

    if (is_leaf_simde(node)) {
        // Check if this leaf node corresponds to a body
        bool found = false;
        for (int i = 0; i < n_bodies; ++i) {
            if (!visited[i] &&
                fabs(node->com_xcomp - bodies[i].m) < 1e-9 &&
                fabs(node->com_ycomp - bodies[i].r) < 1e-9 &&
                fabs(node->com_ycomp - bodies[i].theta) < 1e-9 &&
                fabs(node->com_zcomp - bodies[i].phi) < 1e-9) {

                visited[i] = true; // Mark this body as visited
                found = true;
                break;
            }
        }
        if (!found) {
            printf("Error: Leaf node at (%lf, %lf, %lf) with mass %lf does not match any body.\n",
                   node->com_xcomp, node->com_ycomp, node->com_zcomp, node->mass);
            valid = false; // Mark this subtree as invalid
        }
    }

    // Recursively check all children
    for (int i = 0; i < 8; ++i) {
        if (!verify_tree_simde(node->child[i], bodies, n_bodies, visited)) {
            valid = false; // If any child is invalid, mark this subtree as invalid
        }
    }

    return valid;
}

bool check_tree_simde(const PolarNode *root, const Body *bodies, int n_bodies) {
    bool *visited = calloc(n_bodies, sizeof(bool)); // Track visited bodies
    if (!visited) {
        fprintf(stderr, "Error: Memory allocation failed.\n");
        return false;
    }

    bool result = verify_tree_simde(root, bodies, n_bodies, visited);

    // Check if all bodies were visited
    for (int i = 0; i < n_bodies; ++i) {
        if (!visited[i]) {
            printf("Error: Body at (%lf, %lf, %lf) with mass %lf is not included in the tree.\n",
                   bodies[i].r, bodies[i].theta, bodies[i].phi, bodies[i].m);
            result = false;
        }
    }

    printf("Tree verification %s.\n", result ? "succeeded" : "failed");

    free(visited);
    return result;
}

void fill_space_simde(Body *bodies, int num_bodies) {
    for (int i = 0; i < num_bodies; i++) {
        bodies[i].m = (double)rand() / RAND_MAX;
        bodies[i].r = (double)rand() / RAND_MAX;
        bodies[i].theta = (double)rand() / RAND_MAX;
        bodies[i].phi = (double)rand() / RAND_MAX;


    }
}

void fill_space_cartesian_simde(Body_cartesian *bodies, int num_bodies) {
    // Process 4 bodies at a time using AVX2
    int num_blocks = num_bodies / 4;
    for (int i = 0; i < num_blocks; i++) {
        int base = i * 4;
        int rands[16];

        // Generate 16 random integers for 4 bodies (each has m, x, y, z)
        for (int j = 0; j < 16; j++) {
            rands[j] = rand();
        }

        // Load and convert m values (rands[0], 4, 8, 12) to double and divide
        simde__m128i m_rands_i32 = simde_mm_set_epi32(rands[12], rands[8], rands[4], rands[0]);
        simde__m256d m_rands_f64 = simde_mm256_cvtepi32_pd(m_rands_i32);
        simde__m256d m_divisor = simde_mm256_set1_pd(999999.0);
        simde__m256d m_values = simde_mm256_div_pd(m_rands_f64, m_divisor);

        // Load and convert x values (rands[1], 5, 9, 13)
        simde__m128i x_rands_i32 = simde_mm_set_epi32(rands[13], rands[9], rands[5], rands[1]);
        simde__m256d x_rands_f64 = simde_mm256_cvtepi32_pd(x_rands_i32);
        simde__m256d x_divisor = simde_mm256_set1_pd(RAND_MAX);
        simde__m256d x_values = simde_mm256_div_pd(x_rands_f64, x_divisor);

        // Load and convert y values (rands[2], 6, 10, 14)
        simde__m128i y_rands_i32 = simde_mm_set_epi32(rands[14], rands[10], rands[6], rands[2]);
        simde__m256d y_rands_f64 = simde_mm256_cvtepi32_pd(y_rands_i32);
        simde__m256d y_values = simde_mm256_div_pd(y_rands_f64, x_divisor);

        // Load and convert z values (rands[3], 7, 11, 15)
        simde__m128i z_rands_i32 = simde_mm_set_epi32(rands[15], rands[11], rands[7], rands[3]);
        simde__m256d z_rands_f64 = simde_mm256_cvtepi32_pd(z_rands_i32);
        simde__m256d z_values = simde_mm256_div_pd(z_rands_f64, x_divisor);

        // Store results into the struct array
        double m_arr[4], x_arr[4], y_arr[4], z_arr[4];
        simde_mm256_storeu_pd(m_arr, m_values);
        simde_mm256_storeu_pd(x_arr, x_values);
        simde_mm256_storeu_pd(y_arr, y_values);
        simde_mm256_storeu_pd(z_arr, z_values);

        for (int k = 0; k < 4; k++) {
            bodies[base + k].m = m_arr[k];
            bodies[base + k].x = x_arr[k];
            bodies[base + k].y = y_arr[k];
            bodies[base + k].z = z_arr[k];
        }
    }

    // Handle remaining bodies (if num_bodies % 4 != 0)
    for (int i = num_blocks * 4; i < num_bodies; i++) {
        bodies[i].m = (double)rand() / 999999.0;
        bodies[i].x = (double)rand() / RAND_MAX;
        bodies[i].y = (double)rand() / RAND_MAX;
        bodies[i].z = (double)rand() / RAND_MAX;
    }
}


void calculate_forces_simde(const Body_cartesian *bodies, int n_bodies, double *fx, double *fy, double *fz) {
    PolarNode *root = new_pnode();
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;

    for (int i = 0; i < n_bodies; ++i) {
        polar_insert_simde(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // calculate forces using the tree
    for (int i = 0; i < n_bodies; ++i) {
        polar_force_simde(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, &fx[i], &fy[i], &fz[i]);
    }

}
