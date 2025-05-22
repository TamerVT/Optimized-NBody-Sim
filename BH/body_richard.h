#ifndef BODY_H
#define BODY_H

/* body in polar input form */
typedef struct {
    double m, r, theta, phi;
} Body;

typedef struct __attribute__((packed, aligned(32))) {
    double x, y, z;  /* position */
    double m;     /* mass */
} Body_cartesian;

/* node in polar Barnes–Hut tree */
typedef struct __attribute__((packed, aligned(32))) PolarNode {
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
    struct PolarNode *child[8];                  /* inner/outer × low/high angle x upper/lower angle    */
    bool is_internal;                            /* true if this node is not a leaf                          */
} PolarNode;

#endif // BODY_H
