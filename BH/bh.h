#ifndef POLAR_TREE_H
#define POLAR_TREE_H

#include <stdbool.h>
#include "body.h"

#define THETA 1.0
#define G     6.67408e-11           /* m³ kg⁻¹ s⁻²  */
#define PI    3.14159265358979323846 /* why not use M_PI ?*/

/* node in polar Barnes–Hut tree */
typedef struct PolarNode {
    double mass;                                 /* total mass in this cell                             */
    double com_xcomp, com_ycomp, com_zcomp;      /* centre-of-mass (Cartesian components)               */
    double r_min, r_max;                         /* radial bounds                                       */
    double t_min, t_max;                         /* angular bounds [rad] theta                          */
    double p_min, p_max;                         /* angular bounds [rad] phi                            */
    struct PolarNode *child[8];                  /* inner/outer × low/high angle x upper/lower angle    */
} PolarNode;

PolarNode *new_pnode(void);
void polar_insert(PolarNode *root, double xcomp, double ycomp, double zcomp, double m);
void polar_force(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fx, double *fy, double *fz);
void fill_space(Body *bodies, int num_bodies);
void fill_space_cartesian(Body_cartesian *bodies, int num_bodies);
bool check_tree(const PolarNode *root, const Body *bodies, int n_bodies);

void calculate_forces(const Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz);
#endif // POLAR_TREE_H
