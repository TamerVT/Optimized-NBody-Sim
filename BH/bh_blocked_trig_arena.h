#include "body.h"
#include "bh.h"
#include <stddef.h>
#if defined(__SSE2__) || defined(__aarch64__)
  #include <simde/x86/avx2.h>
  #include <simde/x86/fma.h>
  // #include <simde/x86/svml.h>
  #include <simde/arm/neon.h>
#else
  #warning SSE2/NEON support is not available. Code will not compile.
#endif

typedef struct {
    char *memory;
    size_t total_size;
    size_t offset;
} Arena;


void calculate_forces_blocked_trig_arena(const Body_cartesian *bodies, int num_bodies, double *fr, double *fphi, double *ftheta);
