#include "body.h"
#include "perf.h"

typedef void (*BarnesHutFunc)(const Body_cartesian *, int , double *, double *, double *);
typedef void (*BarnesHutSim)(const Body_cartesian *, int , double *, double *, double *, double *, double *, double *);

//struct for performance metrics
struct PerformanceMetrics {
    double time; // in seconds
    long cycles;
    long instructions;
    long flops; // not available on ARM
    long memory_transfers; // not available on ARM
};

// Structure to hold simulation parameters from file
struct SimulationParams {
    int num_bodies;
    int num_timesteps;
    double dt;
    double epsilon;
    double tol;
};

#define ARRAY_SIZE(x) (sizeof(x) / sizeof(x[0]))

#define EPSILON 1e-6


int get_random_bodies(int num_bodies, Body_cartesian *bodies);

int compare_forces(int num_bodies, double* fr_a, double* fphi_a, double* ftheta_a, double* fr_b, double* fphi_b, double* ftheta_b);

int test(const Body_cartesian *bodies, int num_bodies, BarnesHutFunc func, int num_iterations);
int test(const Body_cartesian *bodies, int num_bodies, BarnesHutFunc func1, BarnesHutFunc func2, int num_iterations);


int simulation(Body_cartesian *bodies, int num_bodies, BarnesHutFunc func, int num_iterations, std::vector<PerformanceMetrics> &perf_metrics);

int get_num_bodies_from_file(const char *filename);
Body_cartesian* read_bodies_from_file(const char *filename, int n_bodies);

// New functions for vSim support
Body_cartesian* read_bodies_from_file_with_params(const char *filename, int n_bodies, SimulationParams *params);
void update_bodies(Body_cartesian *bodies, int num_bodies, const double *fx, const double *fy, const double *fz, double dt);
int run_vsim_simulation(const char *input_file, const char *output_final, const char *output_intermediate, int intermediate_freq, int max_bodies);
void write_bodies_to_csv(const char *filename, const Body_cartesian *bodies, int num_bodies, int timestep);
