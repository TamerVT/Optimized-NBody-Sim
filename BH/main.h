#include "body.h"
#include "perf.h"

typedef void (*BarnesHutFunc)(const Body_cartesian *, int , double *, double *, double *);

//struct for performance metrics
struct PerformanceMetrics {
    double time; // in seconds
    long cycles;
    long instructions;
    long flops; // not available on ARM
};

#define ARRAY_SIZE(x) (sizeof(x) / sizeof(x[0]))

#define EPSILON 1e-6


int get_random_bodies(int num_bodies, Body_cartesian *bodies);

int compare_forces(int num_bodies, double* fr_a, double* fphi_a, double* ftheta_a, double* fr_b, double* fphi_b, double* ftheta_b);

int test(const Body_cartesian *bodies, int num_bodies, BarnesHutFunc func, int num_iterations);
int test(const Body_cartesian *bodies, int num_bodies, BarnesHutFunc func1, BarnesHutFunc func2, int num_iterations);


int simulation(Body_cartesian *bodies, int num_bodies, BarnesHutFunc func, int num_iterations, std::vector<PerformanceMetrics> &perf_metrics);

int get_num_bodies_from_file(const char *filename);
Body_cartesian* read_bodies_from_file(const char *filename);
