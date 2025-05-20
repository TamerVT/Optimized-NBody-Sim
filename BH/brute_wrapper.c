#include <stdlib.h>
#include <math.h>
#include <stdio.h>       // for perror()
#include "body.h"
#include "bh.h"
#include "brute_wrapper.h"   // <- new

// Forward declaration of the exact O(n^2) force routine
// Assumes signature: void compute_forces(const Body bodies[], int n,
//                                       double fx[], double fy[], double fz[]);
extern void compute_forces(const Body_cartesian bodies[], int n,
                           double fx[], double fy[], double fz[]);

// Convert Cartesian force (fx,fy,fz) at position (x,y,z)
// into spherical components (fr, fphi, ftheta)
static void cart_to_sph(double fx, double fy, double fz,
    double x, double y, double z,
    double *fr, double *fphi, double *ftheta)
{
// radius
double r = sqrt(x*x + y*y + z*z) + 1e-15;

// longitude φ = atan2(y,x)  — always well defined
double phi = atan2(y, x);

// colatitude θ = acos(z/r)  — make sure |z/r| <= 1
double cos_theta = z / r;
if (cos_theta >  1.0) cos_theta =  1.0;
if (cos_theta < -1.0) cos_theta = -1.0;
double theta = acos(cos_theta);

double s_t = sin(theta),  c_t = cos(theta);
double s_p = sin(phi),    c_p = cos(phi);

// now project your Cartesian force onto (eₙ, e_φ, e_θ)
*fr     = fx*(s_t*c_p) + fy*(s_t*s_p) + fz*(c_t);
*fphi   = fx*(-s_p   ) + fy*(c_p    ) + fz*(0.0);
*ftheta = fx*(c_t*c_p) + fy*(c_t*s_p) + fz*(-s_t);
}


// A BarnesHutFunc‐compatible wrapper around the exact O(n^2) routine
void brute_wrapper(const Body_cartesian *bodies,
                   int n,
                   double *fr, double *fphi, double *ftheta)
{
    double *fx = calloc(n, sizeof(double));
    double *fy = calloc(n, sizeof(double));
    double *fz = calloc(n, sizeof(double));
    if (!fx || !fy || !fz) {
        perror("calloc");
        exit(EXIT_FAILURE);
    }


    // Compute exact Cartesian forces
    compute_forces((const Body_cartesian*)bodies, n, fx, fy, fz);


    // Convert to spherical components
    for (int i = 0; i < n; ++i) {
        cart_to_sph(fx[i], fy[i], fz[i],
                   bodies[i].x, bodies[i].y, bodies[i].z,
                   &fr[i], &fphi[i], &ftheta[i]);
    }

    free(fx);
    free(fy);
    free(fz);
}
