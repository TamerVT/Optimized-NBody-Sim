#include "body.h"
#ifdef __APPLE__
#include "kperf.h"
#endif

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

#define PERF_SETUP_LINUX \
auto counters = perf::CounterDefinition{}; \
auto event_counter = perf::EventCounter{counters}; \
try { \
    event_counter.add({"instructions", "cycles", "branches", "branch-misses", "cache-misses", "cache-references"}); \
} catch (std::runtime_error& e) { \
    std::cerr << e.what() << std::endl; \
}

#define PERF_START_LINUX \
try { \
    event_counter.start(); \
} catch (std::runtime_error& exception) { \
    std::cerr << exception.what() << std::endl; \
    return 1; \
}

#define PERF_STOP_LINUX \
try { \
    event_counter.stop(); \
} catch (std::runtime_error& exception) { \
    std::cerr << exception.what() << std::endl; \
    return 1; \
} \
const auto result = event_counter.result(); \
const auto cycles = result.get("cycles"); \
const auto instructions = result.get("instructions"); \
long cycles_value, instructions_value; \
if (cycles.has_value() && instructions.has_value()) { \
    cycles_value = cycles.value(); \
    instructions_value = instructions.value(); \
} else { \
    std::cerr << "Error: missing cycles or instructions" << std::endl; \
    return 1; \
}

#define PERF_SETUP_APPLE \
kperf_init(); \
struct performance_counters startperf, endperf;

#define PERF_START_APPLE \
startperf = kperf_get_counters();

#define PERF_STOP_APPLE \
endperf = kperf_get_counters(); \
long cycles_value = endperf.cycles - startperf.cycles; \
long instructions_value = endperf.instructions - startperf.instructions;


int get_random_bodies(int num_bodies, Body_cartesian *bodies);

int compare_forces(int num_bodies, double* fr_a, double* fphi_a, double* ftheta_a, double* fr_b, double* fphi_b, double* ftheta_b);

int test(const Body_cartesian *bodies, int num_bodies, BarnesHutFunc func, int num_iterations);
int test(const Body_cartesian *bodies, int num_bodies, BarnesHutFunc func1, BarnesHutFunc func2, int num_iterations);


int simulation(Body_cartesian *bodies, int num_bodies, BarnesHutFunc func, int count_flops, int num_iterations, std::vector<PerformanceMetrics> &perf_metrics);

int get_num_bodies_from_file(const char *filename);
Body_cartesian* read_bodies_from_file(const char *filename);
