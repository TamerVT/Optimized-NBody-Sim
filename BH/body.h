#ifndef BODY_H
#define BODY_H
#include <stdint.h>
#include <stdlib.h>


/* body in polar input form */
typedef struct {
    double m, r, theta, phi;
} Body;

typedef struct {
    double m;     /* mass */
    double x, y, z;  /* position */
    //double vx, vy;/* velocity (unused here) */
} Body_cartesian;

/* node in polar Barnes–Hut tree */
typedef struct PolarNode {
    double mass;                                 /* total mass in this cell                             */
    double com_xcomp, com_ycomp, com_zcomp;      /* centre-of-mass (Cartesian components)               */
    double r_min, r_max;                         /* radial bounds                                       */
    double t_min, t_max;                         /* angular bounds [rad] theta                          */
    double p_min, p_max;                         /* angular bounds [rad] phi                            */
    struct PolarNode *child[8];                  /* inner/outer × low/high angle x upper/lower angle    */
    int body_index;                              /* original index of the body in the input array       */
} PolarNode;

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

#endif // BODY_H
