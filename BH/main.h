#include "body.h"

typedef void (*BarnesHutFunc)(const Body_cartesian *, int , double *, double *, double *);

#define ARRAY_SIZE(x) (sizeof(x) / sizeof(x[0]))

#define EPSILON 1e-6

int get_random_bodies(int num_bodies, Body_cartesian *bodies);

int compare_forces(int num_bodies, double* fx_a, double* fy_a, double* fz_a, double* fx_b, double* fy_b, double* fz_b);

// compare against first implementation
int test_random(int num_bodies, BarnesHutFunc func);
int test_random2(int num_bodies, BarnesHutFunc func1, BarnesHutFunc func2);

// int test_file(const char *path, BarnesHutFunc func);

// int random_simulation(int num_bodies, bool count_flops);
int random_simulation(int num_bodies, BarnesHutFunc func, int count_flops);

int file_simulation(const char *filename, BarnesHutFunc func, int count_flops);
// // only take first num_bodies
// int file_simulation(const char *filename, BarnesHutFunc func, bool count_flops, int num_bodies);

int get_num_bodies_from_file(const char *filename);
Body_cartesian* read_bodies_from_file(const char *filename);
