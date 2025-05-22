#include <stdio.h>
#include <math.h>
#include <body.h>
#include "flop_counter.h"

#define G           6.67408e-11   /* gravitational constant */
#define SOFTENING   1e-9          /* softening to avoid singularity */


void compute_forces(const Body_cartesian bodies[], int n,
                    double fx[], double fy[], double fz[])
{
    for (int i = 0; i < n; ++i) {
        fx[i] = fy[i] = fz[i] = 0.0;
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            FLOP(3);
            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double dz = bodies[j].z - bodies[i].z;
            FLOP(5);
            double r2 = dx*dx + dy*dy + dz*dz;
            FLOP(3);
            double r  = sqrt(r2) + SOFTENING * SOFTENING;
            FLOP(3);
            /* magnitude of force: G*m_i*m_j / r^2 */
            double f  = G * bodies[i].m * bodies[j].m / r2;
            /* decompose along x, y and z */
            FLOP(9);
            fx[i] += f * (dx / r);
            fy[i] += f * (dy / r);
            fz[i] += f * (dz / r);

        }
    }
}

