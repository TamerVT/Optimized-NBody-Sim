#ifndef BODY_H
#define BODY_H

/* body in polar input form */
typedef struct {
    double m, r, theta, phi;
} Body;

typedef struct {
    double m;     /* mass */
    double x, y, z;  /* position */
    double vx, vy, vz;/* velocity (unused here) */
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

#endif // BODY_H
