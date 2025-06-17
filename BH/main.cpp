#include <stdbool.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <vector>

#include "argparse/argparse.h"

#include "main.h"
// need for proper linking in C++
extern "C" {
    #include "body.h"
    #include "bh.h"
    #include "bh_v1.h"
    #include "bh_v2.h"
    #include "bh_v3.h"
    #include "bh_v4.h"
    #include "bh_v5.h"
    #include "bh_v6.h"
    #include "bh_v7.h"
    #include "bh_v9.h"
    #include "bh_v10.h"
    #include "bh_v11.h"
    #include "flop_counter.h"
    #include "byte_counter.h"
    #include "brute_wrapper.h"
}
// v8 is C++
#include "bh_v8.h"


BarnesHutFunc functions[] = {
    &calculate_forces,
    &calculate_forces_v1,
    &calculate_forces_v2,
    &calculate_forces_v3,
    &calculate_forces_v4,
    &calculate_forces_v5,
    &calculate_forces_v6,
    &calculate_forces_v7,
    &calculate_forces_v8,
    &calculate_forces_v9,
    &calculate_forces_v10,
    &calculate_forces_v11,
    &brute_wrapper

};
int num_implementations = ARRAY_SIZE(functions);


// names of functions
// v1: blocked traversal
// v2: v1 + simplified trig functions
// v3: v2 + arena allocator
// v4: v3 + precalculated trig functions + aligned arrays
// v5: v4 + unrolled precomputation + larger block size
// v6: v5 + precompute boundary box
// v7: v6 + is_leaf flag + some prefetching
// v8: v7 + BFS'ed tree + micro benchmark + C++
// v9: v8 but scalar
// v10: v8 + vectorized tree insert
// v11: v10 + iterative traversal + floats instead of doubles + rsqrt instead of 1/sqrt
const char *names[] = {
    "base",
    "v1",
    "v2",
    "v3",
    "v4",
    "v5",
    "v6",
    "v7",
    "v8",
    "v9",
    "v10",
    "v11",
    "exact_brute"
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

int compare_forces(int num_bodies, double *fr_a, double *fphi_a, double *ftheta_a, double *fr_b, double *fphi_b, double *ftheta_b) {
    for (int i = 0; i < num_bodies; i++) {
        if (fabs(fr_a[i] - fr_b[i]) > EPSILON || fabs(fphi_a[i] - fphi_b[i]) > EPSILON || fabs(ftheta_a[i] - ftheta_b[i]) > EPSILON) {
           // print difference
            printf("Difference in forces for body %d: fr_a = %.10e, fr_b = %.10e, fphi_a = %.10e, fphi_b = %.10e, ftheta_a = %.10e, ftheta_b = %.10e\n",
                i, fr_a[i], fr_b[i], fphi_a[i], fphi_b[i], ftheta_a[i], ftheta_b[i]);
            return 1;
        }
    }
    return 0;
}

const char* bh_name_of(BarnesHutFunc f) {
    for (int i = 0; i < num_implementations; ++i) {
        if (functions[i] == f)
            return names[i];
    }
    return "<unknown>";
}


int test(const Body_cartesian *bodies, int n, BarnesHutFunc func1, BarnesHutFunc func2, int num_iterations) {
    double *fr_a = (double *)calloc(n+3, sizeof(double));
    double *fphi_a = (double *)calloc(n+3, sizeof(double));
    double *ftheta_a = (double *)calloc(n+3, sizeof(double));
    double *fr_b = (double *)calloc(n+3, sizeof(double));
    double *fphi_b = (double *)calloc(n+3, sizeof(double));
    double *ftheta_b = (double *)calloc(n+3, sizeof(double));

    // print names of the functions
    printf("Comparing [%s]  vs  [%s]\n",
        bh_name_of(func1),
        bh_name_of(func2));

    if (!fr_a || !fphi_a || !ftheta_a || !fr_b || !fphi_b || !ftheta_b) {
        fprintf(stderr, "Memory allocation failed\n");
        return -1;
    }

    int comparison = 0;

    for (int i = 0; i < num_iterations; i++) {
        func1(bodies, n, fr_a, fphi_a, ftheta_a);
        func2(bodies, n, fr_b, fphi_b, ftheta_b);

        int comp_ret = compare_forces(n, fr_a, fphi_a, ftheta_a, fr_b, fphi_b, ftheta_b);

        if (comp_ret) {
            fprintf(stderr, "Force calculation mismatch\n");
        }

        if (comparison == 0 && comp_ret != 0) {
            comparison = comp_ret;
        }

        if (i < num_iterations - 1) {
            // zero out fr_a, fphi_a, ftheta_a, fr_b, fphi_b, ftheta_b
            memset(fr_a, 0, n * sizeof(double));
            memset(fphi_a, 0, n * sizeof(double));
            memset(ftheta_a, 0, n * sizeof(double));
            memset(fr_b, 0, n * sizeof(double));
            memset(fphi_b, 0, n * sizeof(double));
            memset(ftheta_b, 0, n * sizeof(double));
        }
    }

    free(fr_a); free(fphi_a); free(ftheta_a);
    free(fr_b); free(fphi_b); free(ftheta_b);
    return comparison;
}

int test(const Body_cartesian *bodies, int n, BarnesHutFunc func, int num_iterations) {
    BarnesHutFunc base_implementation = functions[0];

    return test(bodies, n, base_implementation, func, num_iterations);
}

int simulation(Body_cartesian *bodies,
    int n, BarnesHutFunc func,
    int num_iterations,
    std::vector<PerformanceMetrics> &perf_metrics
    #ifdef ENABLE_FLOP_COUNT
    ,std::vector<uint64_t> &flop_metrics
    ,std::vector<uint64_t> &byte_metrics
    #endif
) {
    double *fr_a = (double *)calloc(n, sizeof(double));
    double *fphi_a = (double *)calloc(n, sizeof(double));
    double *ftheta_a = (double *)calloc(n, sizeof(double));

    if (!fr_a || !fphi_a || !ftheta_a) {
        fprintf(stderr, "Failed to allocate memory for forces\n");
        return -1;
    }

    #ifdef PERFORMANCE_METRICS
    PERF_COUNTER_SETUP(simulation);
    #endif

    for (int i=0; i<num_iterations; i++){
        #ifdef ENABLE_FLOP_COUNT
            flop_reset();
        #endif

        #ifdef PERFORMANCE_METRICS
        PERF_START(simulation);
        #endif

        func(bodies, n, fr_a, fphi_a, ftheta_a);


        #ifdef PERFORMANCE_METRICS
        PERF_STOP(simulation);

        PerformanceMetrics metrics;
        metrics.cycles = PERF_GET_CYCLES(simulation);
        metrics.instructions = PERF_GET_INSTRUCTIONS(simulation);
        metrics.flops = PERF_GET_FLOPS(simulation);
        perf_metrics[i] = metrics;
        #endif


        #ifdef ENABLE_FLOP_COUNT
        uint64_t f = 0;
        f = flop_take();

        uint64_t b = 0;
        b = byte_take();

        flop_metrics[i] = f;
        byte_metrics[i] = b;
        #endif

        if (i < num_iterations - 1) {
            // zero out fr_a, fphi_a, ftheta_a, fr_b, fphi_b, ftheta_b
            memset(fr_a, 0, n * sizeof(double));
            memset(fphi_a, 0, n * sizeof(double));
            memset(ftheta_a, 0, n * sizeof(double));
        }
    }

    free(fr_a); free(fphi_a); free(ftheta_a);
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
Body_cartesian* read_bodies_from_file(const char *filename, int n_bodies) {
    FILE *file = std::fopen(filename, "r");
    if (!file) {
        std::perror("fopen");
        return nullptr;
    }

    char line[512];
    int    num_bodies, n_timesteps;
    double dtime, epsilon, tol;
    int trash;
    printf("n_bodies: %d\n", n_bodies);
    // --- Read the header with fgets+sscanf ---
    if (!std::fgets(line, sizeof(line), file) ||
        std::sscanf(line, "%d", &trash) != 1) {
        std::fprintf(stderr, "Error: could not read num_bodies from header\n");
        std::fclose(file);
        return nullptr;
    }
    if (!std::fgets(line, sizeof(line), file) ||
        std::sscanf(line, "%d", &n_timesteps) != 1) {
        std::fprintf(stderr, "Error: could not read n_timesteps from header\n");
        std::fclose(file);
        return nullptr;
    }
    if (!std::fgets(line, sizeof(line), file) ||
        std::sscanf(line, "%lf", &dtime) != 1) {
        std::fprintf(stderr, "Error: could not read dtime from header\n");
        std::fclose(file);
        return nullptr;
    }
    if (!std::fgets(line, sizeof(line), file) ||
        std::sscanf(line, "%lf", &epsilon) != 1) {
        std::fprintf(stderr, "Error: could not read epsilon from header\n");
        std::fclose(file);
        return nullptr;
    }
    if (!std::fgets(line, sizeof(line), file) ||
        std::sscanf(line, "%lf", &tol) != 1) {
        std::fprintf(stderr, "Error: could not read tol from header\n");
        std::fclose(file);
        return nullptr;
    }

    num_bodies = n_bodies;


    // --- Allocate the array ---
    Body_cartesian *bodies =
        (Body_cartesian*)std::calloc(num_bodies, sizeof(Body_cartesian));
    if (!bodies) {
        std::perror("calloc");
        std::fclose(file);
        return nullptr;
    }

    // --- Read each body line-by-line ---
    int count = 0;
    int lineno = 5;  // we’ve already consumed 5 header lines
    while (count < num_bodies && std::fgets(line, sizeof(line), file)) {
        ++lineno;
        // skip empty or whitespace-only lines
        char *p = line;
        while (*p && isspace(*p)) ++p;
        if (*p == '\0') continue;

        double m, x, y, z, vx, vy, vz;
        int got = std::sscanf(
            line,
            "%lf %lf %lf %lf %lf %lf %lf",
            &m, &x, &y, &z, &vx, &vy, &vz
        );

        if (got != 7) {
            std::fprintf(stderr,
                "Error: malformed body line at %d (got %d of 7 fields):\n"
                "  \"%s\"\n",
                lineno, got, line);
            std::free(bodies);
            std::fclose(file);
            return nullptr;
        }

        bodies[count].m = m;
        bodies[count].x = x;
        bodies[count].y = y;
        bodies[count].z = z;
        ++count;

    }

    if (count != num_bodies) {
        std::fprintf(stderr,
            "Error: expected %d bodies, but only read %d lines\n",
            num_bodies, count);
        std::free(bodies);
        std::fclose(file);
        return nullptr;
    }

    std::fclose(file);
    return bodies;
}


void print_perf_metrics(std::vector<PerformanceMetrics> perf_metrics) {
    for (const auto &metrics : perf_metrics) {
        printf("Cycles: %lu, Instructions: %lu, Flops (Performance Counter): %lu\n", metrics.cycles, metrics.instructions, metrics.flops);
    }
}

int main(int argc, const char **argv) {
    // initialize kperf once
    PERF_INIT_APPLE_COUNTER;

    // use int for bool as argparse expects sizeof(int)
    // nasty bugs otherwise
    int random = false;
    int run_test = false;
    int num_bodies = -1;
    int num_iterations = 1;
    const char *path = NULL;
    const char *implementation = NULL;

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

    #ifdef ENABLE_FLOP_COUNT
        printf("[INFO] Flops counting enabled: don't use for cycle counting\n");
    #endif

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
            Body_cartesian* bodies = (Body_cartesian*)calloc(num_bodies, sizeof(Body_cartesian));
            if (!bodies) {
                fprintf(stderr, "Memory allocation failed\n");
                return 1;
            }
            get_random_bodies(num_bodies, bodies);
            ret = test((const Body_cartesian*)bodies, num_bodies, bh_func, num_iterations);
            free(bodies);
        } else if (path) {
            int file_num = get_num_bodies_from_file(path);
            if (file_num<0 && num_bodies < 0) {
                printf("[ERROR] Failed to read number of bodies from file\n");
                return 1;
            }

            if (file_num < 0) {
                file_num = num_bodies;
            }

            Body_cartesian *bodies = read_bodies_from_file(path, file_num);

            if (!bodies) {
                printf("[ERROR] Failed to read bodies from file\n");
                return 1;
            }
            ret = test(bodies, file_num, bh_func, num_iterations);
            printf("[INFO] Test result: %d\n", ret);
            if (ret != 0) {
                printf("[ERROR] Test failed\n");
            } else {
                printf("[INFO] Test passed\n");
            }
            free(bodies);
        } else {
            ret = 1;
            printf("[ERROR] Testing must be done with random or file input\n");
        }


        if (ret != 0) {
            fprintf(stderr, "Test failed with error code %d\n", ret);
        }

        return ret;
    }

    // vector of PerformanceMetrics
    std::vector<PerformanceMetrics> perf_metrics(num_iterations);
    #ifdef ENABLE_FLOP_COUNT
    std::vector<uint64_t>           flop_metrics(num_iterations);
    std::vector<uint64_t>           byte_metrics(num_iterations);
    #endif

    if (path && !run_test) {

        int n_bodies = get_num_bodies_from_file(path);
        if (num_bodies < 0 && n_bodies < 0) {
            return 1;
        }

        if (num_bodies < 0) {
            num_bodies = n_bodies;
        }

        Body_cartesian *bodies = read_bodies_from_file(path, num_bodies);
        if (!bodies) {
            return 1;
        }

        int ret = simulation(bodies, num_bodies, bh_func, num_iterations, perf_metrics
           #ifdef ENABLE_FLOP_COUNT
           ,flop_metrics
           ,byte_metrics
           #endif
        );
        if (ret != 0) {
            fprintf(stderr, "File simulation failed with error code %d\n", ret);
            return ret;
        }
        #ifdef ENABLE_FLOP_COUNT
        uint64_t sum = 0;
        for (size_t i = 0; i < flop_metrics.size(); i++) {
            sum += flop_metrics[i];
        }

        double average = 0.0;
        if (!flop_metrics.empty()) {
            average = static_cast<double>(sum) / flop_metrics.size();
        }

        printf("Average flops over %zu iterations: %.2f\n", flop_metrics.size(), average);

        uint64_t byte_sum = 0;
        for (size_t i = 0; i < byte_metrics.size(); i++) {
            byte_sum += byte_metrics[i];
        }
        double byte_average = 0.0;
        if (!byte_metrics.empty()) {
            byte_average = static_cast<double>(byte_sum) / byte_metrics.size();
        }
        printf("Average bytes over %zu iterations: %.2f\n", byte_metrics.size(), byte_average);

        #endif
        print_perf_metrics(perf_metrics);
        return 0;
    }

    if (random) {
        if (num_bodies == -1) {
            fprintf(stderr, "Number of bodies not specified\n");
            return 1;
        }

        Body_cartesian *bodies = (Body_cartesian *)calloc(num_bodies, sizeof(Body_cartesian));
        if (!bodies) {
            fprintf(stderr, "Memory allocation failed\n");
            return 1;
        }
        get_random_bodies(num_bodies, bodies);

        int ret = simulation(bodies, num_bodies, bh_func, num_iterations, perf_metrics
            #ifdef ENABLE_FLOP_COUNT
            ,flop_metrics
            ,byte_metrics
            #endif
        );
        if (ret != 0) {
            fprintf(stderr, "Random simulation failed with error code %d\n", ret);
            free(bodies);
            return ret;
        }

        print_perf_metrics(perf_metrics);

        #ifdef ENABLE_FLOP_COUNT
        uint64_t sum = 0;
        for (size_t i = 0; i < flop_metrics.size(); i++) {
            sum += flop_metrics[i];
        }

        double average = 0.0;
        if (!flop_metrics.empty()) {
            average = static_cast<double>(sum) / flop_metrics.size();
        }

        printf("Average flops over %zu iterations: %.2f\n", flop_metrics.size(), average);

        uint64_t byte_sum = 0;
        for (size_t i = 0; i < byte_metrics.size(); i++) {
            byte_sum += byte_metrics[i];
        }
        double byte_average = 0.0;
        if (!byte_metrics.empty()) {
            byte_average = static_cast<double>(byte_sum) / byte_metrics.size();
        }
        printf("Average bytes over %zu iterations: %.2f\n", byte_metrics.size(), byte_average);

        #endif

        free(bodies);
        return 0;
    }

    printf("No task specified, exiting 👋\n");

    return 0;
}
