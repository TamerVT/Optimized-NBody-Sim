
#include <stdbool.h>
#include "body.h"

PolarNode *new_pnode_simde(void);
void polar_insert_simde(PolarNode *root, double xcomp, double ycomp, double zcomp, double m);
void polar_force_simde(PolarNode *n, double xcomp, double ycomp, double zcomp, double m,
                 double *fx, double *fy, double *fz);
void fill_space_simde(Body *bodies, int num_bodies);
void fill_space_cartesian_simde(Body_cartesian *bodies, int num_bodies);
bool check_tree_simde(const PolarNode *root, const Body *bodies, int n_bodies);

void calculate_forces_simde(const Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz);
