#ifndef BRUTE_WRAPPER_H
#define BRUTE_WRAPPER_H

#include "body.h"   // for Body_cartesian
#include "bh.h"     // for BarnesHutFunc

#ifdef __cplusplus
extern "C" {
#endif

/// A “gold-standard” wrapper around compute_forces().
/// Signature matches BarnesHutFunc:
///   void brute_wrapper(const Body_cartesian*, int, double*, double*, double*);
void brute_wrapper(const Body_cartesian *bodies,
                   int n,
                   double *fr, double *fphi, double *ftheta);

#ifdef __cplusplus
}
#endif

#endif // BRUTE_WRAPPER_H
