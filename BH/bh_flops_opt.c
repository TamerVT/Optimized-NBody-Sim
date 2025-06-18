#include "bh.h"
#include "body.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "flop_counter.h"
#include "byte_counter.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct PolarNode_flops_opt {
    double mass;
    double com_xcomp, com_ycomp, com_zcomp;
    double r_min, r_max;
    double t_min, t_max;
    double p_min, p_max;
    double size_sq; 
    struct PolarNode_flops_opt *child[8];
    int body_index;
} PolarNode_flops_opt; 


static inline double distance_sq(double x1, double y1, double z1, double x2, double y2, double z2)
{
    FLOP(8); 
    double dx = x2 - x1, dy = y2 - y1, dz = z2 - z1;
    return dx * dx + dy * dy + dz * dz;
}

static inline double distance(double x1, double y1, double z1, double x2, double y2, double z2)
{
    FLOP(20); 
    return sqrt(distance_sq(x1, y1, z1, x2, y2, z2));
}

/**
 * Force calculation using pre-computed trigonometric values.
 */
static void force(double m1, double x1, double y1, double z1,
           double m2, double x2, double y2, double z2,
           double *fr, double *fphi, double *ftheta,
           double sin_p1, double cos_p1, double sin_t1, double cos_t1)
{
    double r12 = distance(x1, y1, z1, x2, y2, z2);

    FLOP(1); // division
    double inv_r12 = 1.0 / (r12 + 1e-9);

    double dx = x2 - x1;
    double dy = y2 - y1;
    double dz = z2 - z1;

    FLOP(4); // 3 muls, 1 div
    double f_mag = G * m1 * m2 * inv_r12 * inv_r12;
    FLOP(3);
    double Fx = f_mag * dx * inv_r12;
    double Fy = f_mag * dy * inv_r12;
    double Fz = f_mag * dz * inv_r12;

    // Force projection
    FLOP(14);
    double Fr     =   Fx * sin_t1 * cos_p1 + Fy * sin_t1 * sin_p1 + Fz * cos_t1;
    double Fphi   =  -Fx * sin_p1 + Fy * cos_p1;
    double Ftheta =   Fx * cos_t1 * cos_p1 + Fy * cos_t1 * sin_p1 - Fz * sin_t1;

    FLOP(3);
    *fr     += Fr;
    *fphi   += Fphi;
    *ftheta += Ftheta;
}

static int quadrant_polar(const PolarNode_flops_opt *n, double xcomp, double ycomp, double zcomp)
{
    FLOP(18);
    FLOP(12);
    double r = sqrt(xcomp*xcomp + ycomp*ycomp + zcomp*zcomp) + 1e-9;
    FLOP(40);
    double theta = atan2(ycomp, xcomp);
    FLOP(40);
    double phi = acos(zcomp/r);
    if (theta < 0) theta += 2*M_PI;

    double r_mid = 0.5*(n->r_min + n->r_max);
    double t_mid = 0.5*(n->t_min + n->t_max);
    double p_mid = 0.5*(n->p_min + n->p_max);

    int ri = (r >= r_mid);
    int ti = (theta >= t_mid);
    int pi = (phi >= p_mid);
    return ri*4 + ti*2 + pi;
}

static void quad_polar_bbox(const PolarNode_flops_opt *n, int q,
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
    else           { *tmin = t_mid;    *tmax = n->t_max; }

    if (q % 2 == 0) { *pmin = n->p_min; *pmax = p_mid; }
    else            { *pmin = p_mid;    *pmax = n->p_max; }
}

PolarNode_flops_opt *new_pnode_flops_opt(void)
{
    return (PolarNode_flops_opt *)calloc(1, sizeof(PolarNode_flops_opt));
}

static double compute_node_actual_size(const PolarNode_flops_opt *n) {
    FLOP(1);
    double dr = n->r_max - n->r_min;
    FLOP(2);
    double dphi_arc = n->r_max * (n->p_max - n->p_min);
    double max_sin_phi_in_cell;
    FLOP(2);
    if (n->p_min <= M_PI / 2.0 && n->p_max >= M_PI / 2.0) {
        max_sin_phi_in_cell = 1.0;
    } else {
        FLOP(60);
        max_sin_phi_in_cell = fmax(sin(n->p_min), sin(n->p_max));
    }
    FLOP(3);
    double dtheta_arc = n->r_max * max_sin_phi_in_cell * (n->t_max - n->t_min);
    FLOP(2);
    return fmax(dr, fmax(dphi_arc, dtheta_arc));
}

static void polar_insert_flops_opt(PolarNode_flops_opt *root, double xcomp, double ycomp, double zcomp, double m, int body_idx)
{
    if (root->mass == 0.0) {
        root->mass = m;
        root->com_xcomp = xcomp;
        root->com_ycomp = ycomp;
        root->com_zcomp = zcomp;
        root->body_index = body_idx;
        return;
    }

    bool is_leaf = root->child[0] == NULL && root->child[1] == NULL &&
                   root->child[2] == NULL && root->child[3] == NULL &&
                   root->child[4] == NULL && root->child[5] == NULL &&
                   root->child[6] == NULL && root->child[7] == NULL;

    if (is_leaf) {
        int old_body_index = root->body_index;
        root->body_index = -1;
        int oldq = quadrant_polar(root, root->com_xcomp, root->com_ycomp, root->com_zcomp);
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox(root, oldq, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        BYTE(sizeof(PolarNode_flops_opt));
        PolarNode_flops_opt *c = new_pnode_flops_opt();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        double size = compute_node_actual_size(c);
        c->size_sq = size * size; FLOP(1);
        root->child[oldq] = c;
        polar_insert_flops_opt(c, root->com_xcomp, root->com_ycomp, root->com_zcomp, root->mass, old_body_index);
    }

    int q = quadrant_polar(root, xcomp, ycomp, zcomp);
    if (root->child[q] == NULL) {
        double rmin, rmax, tmin, tmax, pmin, pmax;
        quad_polar_bbox(root, q, &rmin, &rmax, &tmin, &tmax, &pmin, &pmax);
        BYTE(sizeof(PolarNode_flops_opt));
        PolarNode_flops_opt *c = new_pnode_flops_opt();
        c->r_min = rmin; c->r_max = rmax;
        c->t_min = tmin; c->t_max = tmax;
        c->p_min = pmin; c->p_max = pmax;
        double size = compute_node_actual_size(c);
        c->size_sq = size * size; FLOP(1);
        root->child[q] = c;
    }
    polar_insert_flops_opt(root->child[q], xcomp, ycomp, zcomp, m, body_idx);

    double M = root->mass + m;
    root->com_xcomp = (root->com_xcomp*root->mass + xcomp*m) / M;
    root->com_ycomp = (root->com_ycomp*root->mass + ycomp*m) / M;
    root->com_zcomp = (root->com_zcomp*root->mass + zcomp*m) / M;
    root->mass = M;
    root->body_index = body_idx;
}

static void polar_force_flops_opt(PolarNode_flops_opt *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fr, double *fphi, double *ftheta,
                 double sin_p1, double cos_p1, double sin_t1, double cos_t1)
{
    FLOP(1);
    if (n->mass == 0.0) return;
    FLOP(6);
    if (n->mass == m && n->com_xcomp == xcomp && n->com_ycomp == ycomp && n->com_zcomp == zcomp) return;

    double dist_sq = distance_sq(xcomp, ycomp, zcomp, n->com_xcomp, n->com_ycomp, n->com_zcomp);
    
    bool is_leaf_node = (n->child[0] == NULL && n->child[1] == NULL &&
                         n->child[2] == NULL && n->child[3] == NULL &&
                         n->child[4] == NULL && n->child[5] == NULL &&
                         n->child[6] == NULL && n->child[7] == NULL);

    FLOP(2);
    if (n->size_sq < (THETA * THETA * dist_sq) || is_leaf_node) {
        force(m, xcomp, ycomp, zcomp, n->mass, n->com_xcomp, n->com_ycomp, n->com_zcomp,
              fr, fphi, ftheta,
              sin_p1, cos_p1, sin_t1, cos_t1);
    } else {
        for (int i = 0; i < 8; ++i)
            if (n->child[i]) {
                polar_force_flops_opt(n->child[i], xcomp, ycomp, zcomp, m, fr, fphi, ftheta,
                            sin_p1, cos_p1, sin_t1, cos_t1);
            }
    }
}

static void free_tree_flops_opt(PolarNode_flops_opt *node) {
    if (!node) return;
    for (int i = 0; i < 8; ++i) {
        if (node->child[i]) {
            free_tree_flops_opt(node->child[i]);
        }
    }
    free(node);
}

void calculate_forces_flops_opt(const Body_cartesian *bodies, int n_bodies, double *fr, double *fphi, double *ftheta) {
    BYTE(sizeof(PolarNode_flops_opt));
    PolarNode_flops_opt *root = new_pnode_flops_opt();
    FLOP(12);
    root->r_min = 0.0; root->r_max = sqrt(3.0);
    root->t_min = 0.0; root->t_max = 2*M_PI;
    root->p_min = 0.0; root->p_max = M_PI;
    double root_size = compute_node_actual_size(root);
    root->size_sq = root_size * root_size; FLOP(1);

    for (int i = 0; i < n_bodies; ++i) {
        polar_insert_flops_opt(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, i);
    }

    // Precomputation of trigonometric values for each body
    double* sin_phi_precomputed = (double*)malloc(n_bodies * sizeof(double));
    double* cos_phi_precomputed = (double*)malloc(n_bodies * sizeof(double));
    double* sin_theta_precomputed = (double*)malloc(n_bodies * sizeof(double));
    double* cos_theta_precomputed = (double*)malloc(n_bodies * sizeof(double));

    for (int i = 0; i < n_bodies; ++i) {
        double x1 = bodies[i].x;
        double y1 = bodies[i].y;
        double z1 = bodies[i].z;
        FLOP(3);
        double r_xy_sq = x1*x1 + y1*y1;
        FLOP(12);
        double r_xy = sqrt(r_xy_sq) + 1e-9;
        FLOP(1);
        double r1_sq = r_xy_sq + z1*z1;
        FLOP(12);
        double r1 = sqrt(r1_sq) + 1e-9;
        FLOP(2);
        double inv_r_xy = 1.0 / r_xy;
        double inv_r1 = 1.0 / r1;
        FLOP(4);
        sin_phi_precomputed[i] = y1 * inv_r_xy;
        cos_phi_precomputed[i] = x1 * inv_r_xy;
        sin_theta_precomputed[i] = r_xy * inv_r1;
        cos_theta_precomputed[i] = z1 * inv_r1;
    }

    // Calculate forces using the tree and precomputed values
    for (int i = 0; i < n_bodies; ++i) {
        polar_force_flops_opt(root, bodies[i].x, bodies[i].y, bodies[i].z, bodies[i].m, 
                    &fr[i], &fphi[i], &ftheta[i],
                    sin_phi_precomputed[i], cos_phi_precomputed[i],
                    sin_theta_precomputed[i], cos_theta_precomputed[i]);
    }

    free_tree_flops_opt(root);
    free(sin_phi_precomputed);
    free(cos_phi_precomputed);
    free(sin_theta_precomputed);
    free(cos_theta_precomputed);
}