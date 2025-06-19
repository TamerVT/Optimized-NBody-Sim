#include "bh.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"
#include "byte_counter.h"

static inline double distance(double x1, double y1, double z1, double x2, double y2, double z2)
{
    FLOP(12); //sqrt
    FLOP(8);

    double dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
    return sqrt(dx*dx + dy*dy + dz*dz);
}


void force(double m1, double x1, double y1, double z1,
                  double m2, double x2, double y2, double z2,
                  double *fr, double *fphi, double *ftheta)
{

    double r12 = distance(x1, y1, z1, x2, y2, z2);

    FLOP(42);
    double inv_r12 = 1.0 / (r12 + 1e-9);

    double dx = x2 - x1;
    double dy = y2 - y1;
    double dz = z2 - z1;

    double f_mag = G * m1 * m2 * inv_r12 * inv_r12;
    double Fx = f_mag * dx * inv_r12;
    double Fy = f_mag * dy * inv_r12;
    double Fz = f_mag * dz * inv_r12;

    FLOP(12);
    double r1 = sqrt(x1 * x1 + y1 * y1 + z1 * z1) + 1e-9;
    FLOP(40);
    double phi1   = atan2(y1, x1);
    FLOP(40);
    double theta1 = acos(z1 / r1);

    FLOP(120);
    double sin_t1 = sin(theta1),  cos_t1 = cos(theta1);
    double sin_p1 = sin(phi1),    cos_p1 = cos(phi1);

    double Fr     =  Fx * sin_t1 * cos_p1 + Fy * sin_t1 * sin_p1 + Fz * cos_t1;
    double Fphi   = -Fx * sin_p1            + Fy * cos_p1;
    double Ftheta =  Fx * cos_t1 * cos_p1 + Fy * cos_t1 * sin_p1 - Fz * sin_t1;

    BYTE(6 * sizeof(double));
    *fr     += Fr;
    *fphi   += Fphi;
    *ftheta += Ftheta;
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
    else       { *rmin = r_mid;    *rmax = n->r_max; }

    if (q % 4 < 2) { *tmin = n->t_min; *tmax = t_mid; }
    else            { *tmin = t_mid;    *tmax = n->t_max; }

    if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
    else            { *pmin = p_mid;    *pmax = n->p_max; }
}

PolarNode *new_pnode(void)
{
    return (PolarNode *)calloc(1, sizeof(PolarNode));
}

void polar_insert(PolarNode *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    BYTE(sizeof(PolarNode));
    FLOP(0);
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
        int oldq = quadrant_polar(root, root->com_xcomp, root->com_ycomp, root->com_zcomp);
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox(root, oldq, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        
        PolarNode *c = new_pnode();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        root->child[oldq] = c;

        polar_insert(c, root->com_xcomp, root->com_ycomp, root->com_zcomp, root->mass, old_body_index);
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
    polar_insert(root->child[q], xcomp, ycomp, zcomp, m, body_idx);

    double M = root->mass + m;
    root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
    root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
    root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
    root->mass = M;
    root->body_index = body_idx;
}

void polar_force(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fr, double *fphi, double *ftheta)
{
    BYTE(sizeof(PolarNode));
    FLOP(1);
    if (n->mass == 0.0) return;
    FLOP(6);
    if (n->mass == m && n->com_xcomp == xcomp && n->com_ycomp == ycomp && n->com_zcomp == zcomp) return;

    FLOP(1);
    double dr = n->r_max - n->r_min;

    FLOP(2);
    double dphi_arc = n->r_max * (n->p_max - n->p_min);

    double max_sin_phi_in_cell;
    FLOP(2);
    if (n->p_min <= PI / 2.0 && n->p_max >= PI / 2.0) {
        max_sin_phi_in_cell = 1.0;
    } else {
        FLOP(60);
        max_sin_phi_in_cell = fmax(sin(n->p_min), sin(n->p_max));
    }

    FLOP(3);
    double dtheta_arc = n->r_max * max_sin_phi_in_cell * (n->t_max - n->t_min);


    double size = fmax(dr, fmax(dphi_arc, dtheta_arc));

    double dist = distance(xcomp, ycomp, zcomp, n->com_xcomp, n->com_ycomp, n->com_zcomp);

    FLOP(2);
    if (size / dist < THETA || (n->child[0] == NULL
                                     && n->child[1] == NULL
                                     && n->child[2] == NULL
                                     && n->child[3] == NULL
                                     && n->child[4] == NULL
                                     && n->child[5] == NULL
                                     && n->child[6] == NULL
                                     && n->child[7] == NULL)) {
        BYTE(3 * sizeof(double));
        force(m, xcomp, ycomp, zcomp, n->mass, n->com_xcomp, n->com_ycomp, n->com_zcomp, fr, fphi, ftheta);
    } else {
        for (int i = 0; i < 8; ++i)
            if (n->child[i]) {
                polar_force(n->child[i], xcomp, ycomp, zcomp, m, fr, fphi, ftheta);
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

void free_tree(PolarNode *node) {
    if (!node) return;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            free_tree(node->child[i]);
        }
    }
    free(node);
}

void calculate_forces(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {
    PolarNode *root = new_pnode();
    FLOP(2);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*PI;
    root->p_min = 0.0; root->p_max = PI;

    for (int i = 0; i < n_bodies; ++i) {
        BYTE(sizeof(Body_cartesian));
        polar_insert(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // calculate forces using the tree
    for (int i = 0; i < n_bodies; ++i) {
        BYTE(sizeof(Body_cartesian) + (3 * sizeof(double)));
        polar_force(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, &fr[i], &fphi[i], &ftheta[i]);
    }

    free_tree(root); // Free the tree after use
}
