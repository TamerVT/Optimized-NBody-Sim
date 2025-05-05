#include <stdbool.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

#include "argparse/argparse.h"

#define NUM_RUNS 2
// change depending on the system
#define CALIBRATE

#include "main.h"
// need for proper linking in C++
extern "C" {
    #include "body.h"
    #include "bh.h"
    #include "bh_simde.h"
}
#ifdef __linux__
#include <perfcpp/event_counter.h>
#endif


#include "flop_counter.h"

BarnesHutFunc functions[] = {
    &calculate_forces,
    &calculate_forces_simde,

};
int num_implementations = ARRAY_SIZE(functions);


// names of functions
const char *names[] = {
    "calculate_forces",
    "calculate_forces_simde"
};

static const char *const usages[] = {
    "PolarBarnesHut -r -n <num_bodies> - run a random simulation for n bodies",
    "PolarBarnesHut -f <file> - run a simulation from a file",
    "PolarBarnesHut -f <file> -n <num_bodies> - run a simulation from a file using n first bodies",
    "PolarBarnesHut -t - run a test simulation",
    "PolarBarnesHut -r -n <num_bodies> -i <implementation> - run a simulation using the specified implementation",
    NULL,
};


int get_random_bodies(int num_bodies, Body_cartesian *bodies) {
    srand(time(NULL));
    for (int i = 0; i < num_bodies; i++) {
        bodies[i].x = (double)rand() / RAND_MAX;
        bodies[i].y = (double)rand() / RAND_MAX;
        bodies[i].z = (double)rand() / RAND_MAX;
        bodies[i].m = (double)rand() / RAND_MAX;
    }
    return 0;
}

int compare_forces(int num_bodies, double *fx_a, double *fy_a, double *fz_a, double *fx_b, double *fy_b, double *fz_b) {
    for (int i = 0; i < num_bodies; i++) {
        if (fabs(fx_a[i] - fx_b[i]) > EPSILON || fabs(fy_a[i] - fy_b[i]) > EPSILON || fabs(fz_a[i] - fz_b[i]) > EPSILON) {
            return 1;
        }
    }
    return 0;
}


int test_random2(int n, BarnesHutFunc func1, BarnesHutFunc func2) {
    double *fx_a = (double *)calloc(n, sizeof(double));
    double *fy_a = (double *)calloc(n, sizeof(double));
    double *fz_a = (double *)calloc(n, sizeof(double));
    double *fx_b = (double *)calloc(n, sizeof(double));
    double *fy_b = (double *)calloc(n, sizeof(double));
    double *fz_b = (double *)calloc(n, sizeof(double));

    if (!fx_a || !fy_a || !fz_a || !fx_b || !fy_b || !fz_b) {
        fprintf(stderr, "Memory allocation failed\n");
        return -1;
    }

    Body_cartesian *bodies = (Body_cartesian *)malloc(n * sizeof(Body_cartesian));
    if (!bodies) {
        fprintf(stderr, "Memory allocation failed\n");
        return -1;
    }
    get_random_bodies(n, bodies);

    func1(bodies, n, fx_a, fy_a, fz_a);
    func2(bodies, n, fx_b, fy_b, fz_b);

    free(bodies);

    int comparison = compare_forces(n, fx_a, fy_a, fz_a, fx_b, fy_b, fz_b);

    if (comparison) {
        fprintf(stderr, "Force calculation mismatch\n");
    }

    free(fx_a); free(fy_a); free(fz_a);
    free(fx_b); free(fy_b); free(fz_b);
    return comparison;
}

int test_random(int n, BarnesHutFunc func) {
    BarnesHutFunc base_implementation = functions[0];
    return test_random2(n, base_implementation, func);
}

int random_simulation(int num_bodies, BarnesHutFunc func, int count_flops) {

    Body_cartesian* bodies = (Body_cartesian *)malloc(num_bodies * sizeof(Body_cartesian));
    if (!bodies) {
        fprintf(stderr, "Failed to allocate memory for bodies\n");
        return -1;
    }

    get_random_bodies(num_bodies, bodies);

    double *fx_a = (double *)calloc(num_bodies, sizeof(double));
    double *fy_a = (double *)calloc(num_bodies, sizeof(double));
    double *fz_a = (double *)calloc(num_bodies, sizeof(double));

    auto counters = perf::CounterDefinition{};
    auto event_counter = perf::EventCounter{counters};

    try {
        event_counter.add({"instructions", "cycles", "branches", "branch-misses", "cache-misses", "cache-references"});
    } catch (std::runtime_error& e) {
        std::cerr << e.what() << std::endl;
    }

    try {
        event_counter.start();
    } catch (std::runtime_error& e) {
        std::cerr << e.what() << std::endl;
    }

    func(bodies, num_bodies, fx_a, fy_a, fz_a);


    event_counter.stop();

    /// Retrieve the result.
    const auto result = event_counter.result();

    /// Query result for specific events.
    const auto cycles = result.get("cycles");
    std::cout << "Took " << cycles.value() << " cycles" << std::endl;

    /// Or, print all counters.
    for (const auto [name, value] : result)
    {
        std::cout << "Counter " << name << " = " << value << std::endl;
    }

    //// Or, print the results as table.
    std::cout << result.to_string() << std::endl;



    free(bodies);
    free(fx_a); free(fy_a); free(fz_a);
    return 0;
}


int get_num_bodies_from_file(const char *path) {
    FILE *file = fopen(path, "r");
    if (!file) {
        fprintf(stderr, "Failed to open file %s\n", path);
        return -1;
    }

    int num_bodies;
    if (fscanf(file, "%d", &num_bodies) != 1) {
        fprintf(stderr, "Failed to read number of bodies from file %s\n", path);
        fclose(file);
        return -1;
    }

    fclose(file);
    return num_bodies;
}

// file format:
// 10000
// 2
// 0.025
// 0.05
// 0.5
// 1.0E-04 5.2131E-03 3.3826E-01 -4.1684E-01 -3.5239E-01 2.0666E-01 6.3292E-01
Body_cartesian* read_bodies_from_file(const char *filename) {
    FILE *file = fopen(filename, "r");
    if (!file) {
        fprintf(stderr, "Failed to open file %s\n", filename);
        return NULL;
    }

    int num_bodies;
    if (fscanf(file, "%d", &num_bodies) != 1) {
        fprintf(stderr, "Failed to read number of bodies from file %s\n", filename);
        fclose(file);
        return NULL;
    }

    Body_cartesian* bodies = (Body_cartesian *)malloc(num_bodies * sizeof(Body_cartesian));
    if (!bodies) {
        fprintf(stderr, "Failed to allocate memory for bodies\n");
        fclose(file);
        return NULL;
    }

    // read 4 integers
    int n_timesteps;
    float dtime;
    float epsilon;
    float tol;

    fscanf(file, "%d", &n_timesteps);
    fscanf(file, "%f", &dtime);
    fscanf(file, "%f", &epsilon);
    fscanf(file, "%f", &tol);

    printf("Timesteps: %d\n", n_timesteps);
    printf("Time step: %.3f\n", dtime);
    printf("Epsilon: %.3f\n", epsilon);
    printf("Tolerance: %.1f\n", tol);

    for (int i = 0; i < num_bodies; i++) {
        if (fscanf(file, "%lf %lf %lf %lf %lf %lf %lf",
                   &bodies[i].x, &bodies[i].y, &bodies[i].z,
                   &bodies[i].x, &bodies[i].x, &bodies[i].x,
                   &bodies[i].m) != 7) {
            fprintf(stderr, "Failed to read body %d from file %s\n", i, filename);
            free(bodies);
            fclose(file);
            return NULL;
        }
    }

    fclose(file);
    return bodies;
}

int file_simulation(const char *path, BarnesHutFunc func, int count_flops) {
    int num_bodies = get_num_bodies_from_file(path);

    // printf("Number of bodies in file: %d\n", num_bodies);

    Body_cartesian* bodies = read_bodies_from_file(path);
    if (!bodies) {
        fprintf(stderr, "Failed to read bodies from file\n");
        return -1;
    }

    double *fx_a = (double *)calloc(num_bodies, sizeof(double));
    double *fy_a = (double *)calloc(num_bodies, sizeof(double));
    double *fz_a = (double *)calloc(num_bodies, sizeof(double));

    func(bodies, num_bodies, fx_a, fy_a, fz_a);

    free(bodies);
    free(fx_a); free(fy_a); free(fz_a);
    return 0;
}

int main(int argc, const char **argv) {

    // use int for bool as argparse expects sizeof(int)
    // nasty bugs otherwise
    int random = false;
    int run_test = false;
    int num_bodies = -1;
    int num_iterations = 1;
    const char *path = NULL;
    const char *implementation = NULL;

    int count_flops = false;
    int print_implementations = false;

    struct argparse_option options[] = {
        OPT_HELP(),
        OPT_GROUP("Basic options"),
        OPT_BOOLEAN('r', "random", &random, "initialize with random bodies", NULL, 0, 0),
        OPT_STRING('f', "file", &path, "file to csv", NULL, 0, 0),
        OPT_STRING('i', "implementation", &implementation, "implementation to use", NULL, 0, 0),
        OPT_BOOLEAN('t', "test", &run_test, "run a test simulation", NULL, 0, 0),
        OPT_INTEGER('n', "num_bodies", &num_bodies, "number of bodies in simulation", NULL, 0, 0),
        OPT_INTEGER(0, "iterations", &num_iterations, "number of iterations to run", NULL, 0, 0),
        OPT_GROUP("Output options"),
        OPT_BOOLEAN('c', "count_flops", &count_flops, "count flops and print", NULL, 0, 0),
        OPT_BOOLEAN(0, "print_implementations", &print_implementations, "print available implementations", NULL, 0, 0),
        OPT_END(),
    };

    struct argparse argparse;
    argparse_init(&argparse, options, usages, 0);
    argparse_describe(&argparse, "\nBarnes-Hut implementation in C by team39💀", "\nAdditional description of the program after the description of the arguments.");
    argc = argparse_parse(&argparse, argc, argv);


    if (path != NULL)
        printf("path: %s\n", path);
    if (num_bodies >= 0)
        printf("number of bodies: %d\n", num_bodies);
    if (argc != 0) {
        printf("argc: %d\n", argc);
        int i;
        for (i = 0; i < argc; i++) {
            printf("argv[%d]: %s\n", i, *(argv + i));
        }
    }

    if (print_implementations) {

        printf("Available implementations: %i\n", num_implementations);
        // iterate through *names
        for (int i = 0; i < num_implementations; i++) {
            printf("- %s\n", names[i]);
        }
        return 0;
    }


    if (count_flops) {
        printf("[INFO] Flops counting enabled: don't use for cycle counting\n");
    }


    BarnesHutFunc bh_func = NULL;
    if (implementation == NULL) {
        printf("No implementation specified, using default\n");
        bh_func = &calculate_forces;
    } else {
        for (int i = 0; i < num_implementations; i++) {
            if (strcmp(implementation, names[i]) == 0) {
                bh_func = functions[i];
                break;
            }
        }
        if (bh_func == NULL) {
            fprintf(stderr, "Invalid implementation specified: %s\n", implementation);
            return 1;
        }
    }

    if (run_test) {
        if (num_bodies == -1) {
            fprintf(stderr, "Number of bodies not specified\n");
            return 1;
        }
        printf("[INFO] Running test with %d bodies\n", num_bodies);
        int ret;
        if (random){
            for (int i=0; i<num_iterations; i++){
                ret = test_random(num_bodies, bh_func);
            }
        } else if (path) {
            // ret = test_file(path, bh_func);
        } else {
            ret = 1;
            printf("[ERROR] Testing must be done with random or file input\n");
        }


        if (ret != 0) {
            fprintf(stderr, "Test failed with error code %d\n", ret);
        }

        return ret;
    }

    if (path && !run_test) {

        for (int i=0; i<num_iterations; i++){
            int ret = file_simulation(path, bh_func, count_flops);
            if (ret != 0) {
                fprintf(stderr, "File simulation failed with error code %d\n", ret);
                return ret;
            }
        }
        return 0;
    }


    if (random) {
        if (num_bodies == -1) {
            fprintf(stderr, "Number of bodies not specified\n");
            return 1;
        }
        for (int i=0; i<num_iterations; i++){
            int ret = random_simulation(num_bodies, bh_func, count_flops);
            if (ret != 0) {
                fprintf(stderr, "Random simulation failed with error code %d\n", ret);
                return ret;
            }
        }
        return 0;
    }

    printf("No task specified, exiting 👋\n");

    return 0;
}
