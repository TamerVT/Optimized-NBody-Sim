#ifndef POLAR_TREE_H
#define POLAR_TREE_H

#include <stdbool.h>
#include "body.h"

#define THETA 0.5
#define G     6.67408e-11           /* m³ kg⁻¹ s⁻²  */
#define G_SIM 5e-7                  /* m³ kg⁻¹ s⁻² - larger G for simulations */
#define PI    3.14159265358979323846 /* why not use M_PI ?*/

PolarNode *new_pnode(void);
void polar_insert(PolarNode *root, double xcomp, double ycomp, double zcomp, double m, int body_idx);
void polar_force(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fr, double *fphi, double *ftheta);
void fill_space(Body *bodies, int num_bodies);
void fill_space_cartesian(Body_cartesian *bodies, int num_bodies);
bool check_tree(const PolarNode *root, const Body *bodies, int n_bodies);
void free_tree(PolarNode *root);

void calculate_forces(const Body_cartesian *bodies, int num_bodies, double *fr, double *fphi, double *ftheta);
#endif // POLAR_TREE_H
