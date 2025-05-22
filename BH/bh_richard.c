#include "bh.h"
#include "body_richard.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <immintrin.h> // Required for AVX intrinsics
#include <stdio.h>
#include "flop_counter.h"


static inline double distance(double x1, double y1, double z1, double x2, double y2, double z2)
{
    // assuming sqrt is one flop, which apparently is the case in literature
    FLOP(9);

    double dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
    return sqrt(dx*dx + dy*dy + dz*dz);
}

static void force(double m1, double x1, double y1, double z1,
                  double m2, double x2, double y2, double z2,
                  double *fx, double *fy, double *fz)
{
    double r = distance(x1, y1, z1, x2, y2, z2);

    FLOP(17);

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
}

static int quadrant_polar(const PolarNode *n, double xcomp, double ycomp, double zcomp)
{
    FLOP(23);
    double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp);
    double theta = atan2(ycomp, xcomp);
    double phi = acos(zcomp/r);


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
    else       { *rmin = r_mid;    *rmax = n->r_max; }

    if (q % 4 < 2) { *tmin = n->t_min; *tmax = t_mid; }
    else            { *tmin = t_mid;    *tmax = n->t_max; }

    if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
    else            { *pmin = p_mid;    *pmax = n->p_max; }
}

void assert(bool condition)
{
    if (!condition) {
        fprintf(stderr, "Assertion failed\n");
        exit(EXIT_FAILURE);
    }
}

static void quad_polar_bbox_vectorized(const PolarNode *n, int q,
    double *rmin, double *rmax,
    double *tmin, double *tmax,
    double *pmin, double *pmax)
{
FLOP(6);

double result[4];
__m256d added = _mm256_add_pd(_mm256_load_pd(&n->r_min), _mm256_load_pd(&n->r_max));
__m256d mid = _mm256_mul_pd(added, _mm256_set1_pd(0.5));
_mm256_store_pd(result, mid);

if (q < 4) { *rmin = n->r_min; *rmax = result[0]; }
else       { *rmin = result[0];    *rmax = n->r_max; }

if (q % 4 < 2) { *tmin = n->t_min; *tmax = result[1]; }
else            { *tmin = result[1];    *tmax = n->t_max; }

if (q % 2 == 0) { *pmin = n->p_min; *pmax = result[2]; }
else            { *pmin = result[2];    *pmax = n->p_max; }
}

PolarNode *new_pnode(void)
{
    char* p;
    
    if (posix_memalign((void **)&p, 32, sizeof(PolarNode))) {
        fprintf(stderr, "Memory allocation failed\n");
        exit(EXIT_FAILURE);
    }
    memset(p, 0, sizeof(PolarNode));
    return (PolarNode *)p;
}

void polar_insert_vectorized(PolarNode *root, Body_cartesian* body) //, double xcomp, double ycomp, double zcomp, double m)
{
    FLOP(0);

    double result[4];
    __m256d min = _mm256_load_pd(&root->r_min);
    __m256d max = _mm256_load_pd(&root->r_max);
    __m256d added = _mm256_add_pd(min, max);
    __m256d mid = _mm256_mul_pd(added, _mm256_set1_pd(0.5));
    _mm256_store_pd(result, mid);
    if (!root->is_internal) {                  /* first subdivision            */
        // __m256d coords = _mm256_load_pd(root);
        // __m256d r2 = _mm256_mul_pd(coords, coords);
        // __m256d shuffled = _mm256_permute4x64_pd(r2, _MM_SHUFFLE(3, 0, 1, 2));
        // __m256d hadd = _mm256_hadd_pd(r2, shuffled);

        double r = sqrt(root->com_xcomp*root->com_xcomp + root->com_ycomp*root->com_ycomp + root->com_zcomp*root->com_zcomp);
        double theta = atan2(root->com_ycomp, root->com_xcomp);
        double phi = acos(root->com_zcomp/r);

        __m256d rthetaphi = _mm256_set_pd(0.0, phi, theta, r);

        

        PolarNode *c = new_pnode();
        __m256d cmp_res = _mm256_cmp_pd(rthetaphi, mid, _CMP_LT_OQ);

        __m256d new_mins = _mm256_blendv_pd(mid, min, cmp_res);
        __m256d new_maxs = _mm256_blendv_pd(max, mid, cmp_res);
        _mm256_store_pd(&c->r_min, new_mins);
        _mm256_store_pd(&c->r_max, new_maxs);


        
        c->com_xcomp = root->com_xcomp;
        c->com_ycomp = root->com_ycomp;
        c->com_zcomp = root->com_zcomp;
        c->mass = root->mass;

        int oldq = 0;

    

        if (r >= result[0]) { oldq += 4; }

        if (theta >= result[1]) { oldq += 2; }

        if (phi >= result[2]) { oldq += 1; }

        root->child[oldq] = c;
        root->is_internal = true;
    }

    // int q = quadrant_polar(root, body->x, body->y, body->z);
    double r = sqrt(body->x*body->x + body->y*body->y + body->z*body->z);
    double theta = atan2(body->y, body->x);
    double phi = acos(body->z/r);


    __m256d rthetaphi = _mm256_set_pd(0.0, phi, theta, r);

    int q = 0;
    if (r >= result[0]) { q += 4; }

    if (theta >= result[1]) { q += 2; }

    if (phi >= result[2]) { q += 1; }

    if (root->child[q] == NULL) {
        PolarNode *c = new_pnode();
        __m256d cmp_res = _mm256_cmp_pd(rthetaphi, mid, _CMP_LT_OQ);
    
        __m256d new_mins = _mm256_blendv_pd(mid, min, cmp_res);
        __m256d new_maxs = _mm256_blendv_pd(max, mid, cmp_res);
        _mm256_store_pd(&c->r_min, new_mins);
        _mm256_store_pd(&c->r_max, new_maxs);

        c->com_xcomp = body->x;
        c->com_ycomp = body->y;
        c->com_zcomp = body->z;
        c->mass = body->m;

        root->child[q] = c;
        return;
    }
    polar_insert_vectorized(root->child[q], body);

    __m256d M = _mm256_set_pd(root->mass + body->m, root->mass + body->m, root->mass + body->m, 1.0);
    __m256d mass = _mm256_set1_pd(root->mass);
    __m256d root_coords = _mm256_load_pd(&root->com_xcomp);
    __m256d invoc_coords = _mm256_set_pd(body->x, body->y, body->z, 1.0); // 1.0 * m + root->mass yields big M in last double.
    __m256d intermediate = _mm256_add_pd(_mm256_mul_pd(root_coords, mass), _mm256_mul_pd(invoc_coords, _mm256_set1_pd(body->m))); // TODO: Rewrite with FMA
    _mm256_store_pd(&root->com_xcomp, _mm256_div_pd(intermediate, M));
}

void polar_insert(PolarNode *root, double xcomp, double ycomp, double zcomp, double m)
{
    FLOP(0);
    if (root->mass == 0.0) {                       /* empty cell → store body      */
        root->mass = m;
        root->com_xcomp = xcomp;
        root->com_ycomp = ycomp;
        root->com_zcomp = zcomp;
        return;
    }

    if (!root->is_internal) {                  /* first subdivision            */
        int oldq = quadrant_polar(root, root->com_xcomp, root->com_ycomp, root->com_zcomp);
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox(root, oldq, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        PolarNode *c = new_pnode();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        root->child[oldq] = c;
        root->is_internal = true;
        polar_insert(c, root->com_xcomp, root->com_ycomp, root->com_zcomp, root->mass);
    }

    int q = quadrant_polar(root, xcomp, ycomp, zcomp);
    if (root->child[q] == NULL) {
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox(root, q, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        PolarNode *c = new_pnode();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        root->child[q] = c;
    }
    polar_insert(root->child[q], xcomp, ycomp, zcomp, m);

    double M = root->mass + m;
    root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
    root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
    root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
    root->mass = M;
}

void polar_force(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fx, double *fy, double *fz)
{
    FLOP(1);
    if (n->mass == 0.0) return;
    if (n->mass == m && n->com_xcomp == xcomp && n->com_ycomp == ycomp && n->com_zcomp == zcomp) return; /* Why do we check for r->mass == m? Does it even matter? */

    double size = n->r_max - n->r_min;
    double dist = distance(xcomp, ycomp, zcomp, n->com_xcomp, n->com_ycomp, n->com_zcomp);

    if (size/dist < THETA || !n->is_internal) {
        force(m, xcomp, ycomp, zcomp, n->mass, n->com_xcomp, n->com_ycomp, n->com_zcomp, fx, fy, fz);
    } else {
        for (int i = 0; i < 8; ++i)
            if (n->child[i]) {
                polar_force(n->child[i], xcomp, ycomp, zcomp, m, fx, fy, fz);
            }
    }
}

static bool is_leaf(const PolarNode *node) {
    FLOP(0);
    for (int i = 0; i < 8; ++i) {
        if (node->child[i] != NULL) {
            return false; // If any child exists, it's not a leaf
        }
    }
    return true;
}

static bool verify_tree(const PolarNode *node, const Body *bodies, int n_bodies, bool *visited) {
    if (node == NULL) {
        return true; // Null nodes are valid
    }

    bool valid = true; // Track the validity of the current subtree

    if (is_leaf(node)) {
        // Check if this leaf node corresponds to a body
        bool found = false;
        for (int i = 0; i < n_bodies; ++i) {
            FLOP(4); // worst case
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
        if (!verify_tree(node->child[i], bodies, n_bodies, visited)) {
            valid = false; // If any child is invalid, mark this subtree as invalid
        }
    }

    return valid;
}

bool check_tree(const PolarNode *root, const Body *bodies, int n_bodies) {
    FLOP(0);
    bool *visited = (bool *)calloc(n_bodies, sizeof(bool)); // Track visited bodies
    if (!visited) {
        fprintf(stderr, "Error: Memory allocation failed.\n");
        return false;
    }

    bool result = verify_tree(root, bodies, n_bodies, visited);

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

void fill_space(Body *bodies, int num_bodies) {
    for (int i = 0; i < num_bodies; i++) {
        FLOP(4);

        bodies[i].m = (double)rand() / RAND_MAX;
        bodies[i].r = (double)rand() / RAND_MAX;
        bodies[i].theta = (double)rand() / RAND_MAX;
        bodies[i].phi = (double)rand() / RAND_MAX;


    }
}

void fill_space_cartesian(Body_cartesian *bodies, int num_bodies) {
    for (int i = 0; i < num_bodies; i++) {
        FLOP(4);

        bodies[i].m = (double)rand() / 999999; // TODO: Implement a more realistic mass distribution
        bodies[i].x = (double)rand() / RAND_MAX;
        bodies[i].y = (double)rand() / RAND_MAX;
        bodies[i].z = (double)rand() / RAND_MAX;
    }
}

void calculate_forces(const Body_cartesian *bodies, int n_bodies, double *fx, double *fy, double *fz) {
    PolarNode *root = new_pnode();
    FLOP(2);
    root->r_min = 0.0; root->r_max = sqrt(2.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;

    for (int i = 0; i < n_bodies; ++i) {
        polar_insert_vectorized(root, &bodies[i]);
    }

    // calculate forces using the tree
    for (int i = 0; i < n_bodies; ++i) {
        polar_force(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, &fx[i], &fy[i], &fz[i]);
    }

}
