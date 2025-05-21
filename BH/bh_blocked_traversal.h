#include "body.h"

void calculate_forces_blocked_traversal(const Body_cartesian *bodies, int num_bodies, double *fr, double *fphi, double *ftheta);
void traverse_packed(PolarNode *node, int start_body_idx, double *x_array, double *y_array, double *z_array, double *m_array, double *f_x, double *f_y, double *f_z);
