#include "body.h"
#if defined(__SSE2__) || defined(__aarch64__)
  #include <simde/x86/avx2.h>
  #include <simde/x86/fma.h>
  // #include <simde/x86/svml.h>
  #include <simde/arm/neon.h>
#else
  #warning SSE2/NEON support is not available. Code will not compile.
#endif

void calculate_forces_blocked_traversal(const Body_cartesian *bodies, int num_bodies, double *fr, double *fphi, double *ftheta);
void traverse_packed(PolarNode *node, int start_body_idx, double *x_array, double *y_array, double *z_array, double *m_array, double *f_x, double *f_y, double *f_z);
void polar_force_packed(PolarNode *node, simde__m256d x, simde__m256d y, simde__m256d z, simde__m256d m, simde__m256d mask, simde__m256d *f_x, simde__m256d *f_y, simde__m256d *f_z);
