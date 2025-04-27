#include <stdio.h>
#include <math.h>

#define G           6.67408e-11   /* gravitational constant */
#define SOFTENING   1e-9          /* softening to avoid singularity */

typedef struct {
    double m;     /* mass */
    double x, y, z;  /* position */
    double vx, vy;/* velocity (unused here) */
} Body;

/* compute all pairwise forces on bodies[0..n-1], storing into fx[], fy[] */
void compute_forces(const Body bodies[], int n, double fx[], double fy[], double fz[]) {
    for (int i = 0; i < n; ++i) {
        fx[i] = fy[i] = fz[i] = 0.0;
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double dz = bodies[j].z - bodies[i].z;
            double r2 = dx*dx + dy*dy + dz*dz + SOFTENING;
            double r  = sqrt(r2);
            /* magnitude of force: G*m_i*m_j / r^2 */
            double f  = G * bodies[i].m * bodies[j].m / r2;
            /* decompose along x, y and z */
            fx[i] += f * (dx / r);
            fy[i] += f * (dy / r);
            fz[i] += f * (dz / r);

        }
    }
}

int main(void) {
    /* --- Test 1: Square-corner quartet --- */
    // m, x, y, z, vx, vy
    Body bodies1[] = {
        {1.0, 0.0, 0.0, 0.0, 0,0},
        {1.0, 1.0, 0.0, 0.0, 0,0},
        {1.0, 1.0, 1.0, 0.0, 0,0},
        {1.0, 0.0, 1.0, 0.0, 0,0}
    };
    int n1 = 4;
    double fx1[4], fy1[4], fz1[4];

    compute_forces(bodies1, n1, fx1, fy1, fz1);
    printf("=== Test 1: Square-Corner Quartet ===\n");
    for (int i = 0; i < n1; ++i)
        printf("Body %d: fx = %.3e, fy = %.3e, fz = %.3e N\n", i, fx1[i], fy1[i], fz1[i]);

    /* --- Test 2: Cluster + Outlier --- */
    Body bodies2[] = {
        { 5.0, 0.05, 0.06, 0.02, 0,0},  // Cluster body 1
        { 4.0, 0.09, 0.02, 0.01, 0,0},  // Cluster body 2
        { 6.0, 0.08, 0.11, 0.03, 0,0},  // Cluster body 3
        { 5.0, 0.03, 0.09, 0.04, 0,0},  // Cluster body 4
        { 4.0, 0.07, 0.05, 0.02, 0,0},  // Cluster body 5
        {40.0, 0.90, 0.80, 0.70, 0,0}   // Outlier body
    };
    int n2 = 6;
    double fx2[6], fy2[6], fz2[6];

    compute_forces(bodies2, n2, fx2, fy2, fz2);
    printf("\n=== Test 2: Cluster + Outlier ===\n");
    for (int i = 0; i < n2; ++i)
        printf("Body %d: fx = %.3e, fy = %.3e, fz = %.3e N\n", i, fx2[i], fy2[i], fz2[i]);

    /* --- Test 3: Random 20 --- */
    Body bodies3[] = {
        {3.3, 0.639, 0.025, 0.312, 0,0}, {6.9, 0.275, 0.224, 0.456, 0,0},
        {2.7, 0.736, 0.676, 0.123, 0,0}, {4.4, 0.892, 0.086, 0.789, 0,0},
        {9.9, 0.422, 0.029, 0.654, 0,0}, {8.0, 0.028, 0.218, 0.987, 0,0},
        {5.5, 0.367, 0.505, 0.321, 0,0}, {9.0, 0.416, 0.026, 0.432, 0,0},
        {1.3, 0.045, 0.198, 0.543, 0,0}, {7.2, 0.590, 0.602, 0.654, 0,0},
        {2.1, 0.607, 0.575, 0.765, 0,0}, {8.5, 0.716, 0.513, 0.876, 0,0},
        {7.9, 0.005, 0.325, 0.987, 0,0}, {1.6, 0.992, 0.093, 0.198, 0,0},
        {6.6, 0.828, 0.419, 0.309, 0,0}, {2.0, 0.771, 0.437, 0.420, 0,0},
        {9.4, 0.633, 0.432, 0.531, 0,0}, {4.8, 0.230, 0.437, 0.642, 0,0},
        {2.8, 0.368, 0.858, 0.753, 0,0}, {1.1, 0.957, 0.094, 0.864, 0,0}
    };
    int n3 = 20;
    double fx3[20], fy3[20], fz3[20];

    compute_forces(bodies3, n3, fx3, fy3, fz3);
    printf("\n=== Test 3: Random 20 ===\n");
    for (int i = 0; i < n3; ++i)
        printf("Body %d: fx = %.3e, fy = %.3e, fz = %.3e N\n", i, fx3[i], fy3[i], fz3[i]);

    return 0;
}
