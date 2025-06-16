#ifndef PERF_H
#define PERF_H

#include <stdio.h>

#ifdef PERFORMANCE_METRICS

#ifdef __APPLE__
#include "kperf.h"
#endif

#ifdef __linux__
#include <perfcpp/event_counter.h>
#endif

// Define performance counter variables for a given counter name
#define PERF_DEFINE_COUNTER(name) \
    static long name##_cycles = 0, name##_instructions = 0, name##_flops = 0; \
    static bool name##_active = false;

// Linux-specific macros, this shit is cursed af and highly dependent on hw
// CPUs may have diff #registers, may not report errors and simply return zero
#ifdef __linux__
#define PERF_DEFINE_LINUX_COUNTER(name) \
    auto name##_config = perf::Config{}; \
    name##_config.is_debug(false); \
    perf::CounterDefinition name##_counters = perf::CounterDefinition{}; \
    name##_counters.add("FP_ARITH_INST_RETIRED.SCALAR_DOUBLE", 0x5301c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.SCALAR_SINGLE", 0x5302c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.128B_PACKED_DOUBLE", 0x5304c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.128B_PACKED_SINGLE", 0x5308c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.256B_PACKED_DOUBLE", 0x5310c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.256B_PACKED_SINGLE", 0x5320c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.512B_PACKED_DOUBLE", 0x5340c7);\
    name##_counters.add("FP_ARITH_INST_RETIRED.512B_PACKED_SINGLE", 0x5380c7);\
    name##_counters.add("flops", "FP_ARITH_INST_RETIRED.SCALAR_DOUBLE + FP_ARITH_INST_RETIRED.SCALAR_SINGLE + \
        2 * FP_ARITH_INST_RETIRED.128B_PACKED_DOUBLE + 4 * FP_ARITH_INST_RETIRED.128B_PACKED_SINGLE + 4 * FP_ARITH_INST_RETIRED.256B_PACKED_DOUBLE + \
        8 * FP_ARITH_INST_RETIRED.256B_PACKED_SINGLE + 8 * FP_ARITH_INST_RETIRED.512B_PACKED_DOUBLE + 16 * FP_ARITH_INST_RETIRED.512B_PACKED_SINGLE"); \
    perf::EventCounter name##_counter = perf::EventCounter{ name##_counters, name##_config }; \
    try { \
        name##_counter.add({"instructions", "cycles", "branches", "branch-misses"}, perf::EventCounter::Schedule::Separate); \
    } catch (std::runtime_error& e) { \
        std::cerr << #name << " " << e.what() << std::endl; \
    } \
    try { \
        name##_counter.add("flops", perf::EventCounter::Schedule::Separate); \
    } catch (std::runtime_error& e) { \
        std::cerr << #name << " " << e.what() << std::endl; \
    }


#define PERF_START_LINUX_COUNTER(name) \
    do { \
        if (!name##_active) { \
            try { \
                name##_counter.start(); \
                name##_active = true; \
            } catch (std::runtime_error& exception) { \
                std::cerr << #name " counter start error: " << exception.what() << std::endl; \
            } \
        } \
    } while(0)

#define PERF_STOP_LINUX_COUNTER(name) \
    do { \
        if (name##_active) { \
            try { \
                name##_counter.stop(); \
                const auto result = name##_counter.result(); \
                const auto cycles = result.get("cycles"); \
                const auto instructions = result.get("instructions"); \
                const auto flops = result.get("flops"); \
                if (flops) { \
                    name##_flops = flops.value(); \
                } else { \
                    std::cerr << #name " counter 'flops' not available." << std::endl; \
                } \
                if (cycles && instructions) { \
                    name##_cycles = cycles.value(); \
                    name##_instructions = instructions.value(); \
                } \
                name##_active = false; \
                name##_counter.close(); \
            } catch (std::runtime_error& exception) { \
                std::cerr << #name " counter stop error: " << exception.what() << std::endl; \
            } \
        } \
    } while(0)
#else
// Empty Linux macros when not on Linux
#define PERF_DEFINE_LINUX_COUNTER(name)
#define PERF_START_LINUX_COUNTER(name) do { } while(0)
#define PERF_STOP_LINUX_COUNTER(name) do { } while(0)
#endif

// Apple-specific macros
#ifdef __APPLE__
// MUST only be called once in a function
#define PERF_INIT_APPLE_COUNTER \
    do { \
        if (!kperf_init()) { \
            fprintf(stderr, "Warning: Failed to initialize kperf on Apple system\n"); \
        } \
    } while(0)

#define PERF_DEFINE_APPLE_COUNTER(name) \
    static struct performance_counters name##_start, name##_end;

#define PERF_START_APPLE_COUNTER(name) \
    do { \
        name##_start = kperf_get_counters(); \
        name##_active = true; \
    } while(0)

#define PERF_STOP_APPLE_COUNTER(name) \
    do { \
        if (name##_active) { \
            name##_end = kperf_get_counters(); \
            name##_cycles = name##_end.cycles - name##_start.cycles; \
            name##_instructions = name##_end.instructions - name##_start.instructions; \
            name##_active = false; \
        } \
    } while(0)
#else
// Empty Apple macros when not on Apple
#define PERF_INIT_APPLE_COUNTER do { } while(0)
#define PERF_DEFINE_APPLE_COUNTER(name)
#define PERF_START_APPLE_COUNTER(name) do { } while(0)
#define PERF_STOP_APPLE_COUNTER(name) do { } while(0)
#endif

// Platform-agnostic macros
#define PERF_COUNTER_SETUP(name) \
    PERF_DEFINE_COUNTER(name) \
    PERF_DEFINE_LINUX_COUNTER(name) \
    PERF_DEFINE_APPLE_COUNTER(name)

#define PERF_START(name) \
    do { \
        PERF_START_LINUX_COUNTER(name); \
        PERF_START_APPLE_COUNTER(name); \
    } while(0)

#define PERF_STOP(name) \
    do { \
        PERF_STOP_LINUX_COUNTER(name); \
        PERF_STOP_APPLE_COUNTER(name); \
    } while(0)

#define PERF_PRINT_COUNTER(name, description) \
    printf("%s - Cycles: %ld, Instructions: %ld\n", description, name##_cycles, name##_instructions)

#define PERF_GET_CYCLES(name) (name##_cycles)
#define PERF_GET_INSTRUCTIONS(name) (name##_instructions)
#define PERF_GET_FLOPS(name) (name##_flops)

#else
// Empty macros when performance metrics are disabled
#define PERF_COUNTER_SETUP(name)
#define PERF_START(name) do { } while(0)
#define PERF_STOP(name) do { } while(0)
#define PERF_PRINT_COUNTER(name, description)
#define PERF_GET_CYCLES(name) (0)
#define PERF_GET_INSTRUCTIONS(name) (0)
#define PERF_INIT_APPLE_COUNTER do { } while(0)
#endif

#endif // PERF_H
