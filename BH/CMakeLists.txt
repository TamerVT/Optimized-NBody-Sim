cmake_minimum_required(VERSION 3.10)

# Set the project name and version
project(PolarBarnesHut VERSION 1.0 LANGUAGES C CXX)
set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED True)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Generate compile_commands.json for IDE support
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Options
option(ENABLE_FLOP_COUNTER "Enable FLOP counter builds" ON)
option(ENABLE_PERFORMANCE_METRICS "Enable performance metrics" ON)
option(ENABLE_MICRO_PERFORMANCE_METRICS "Enable micro performance metrics" OFF)
option(ENABLE_ASSEMBLY_OUTPUT "Generate assembly output for specified files" OFF)
option(ENABLE_PGO_GENERATE "Generate PGO profile data for MAX version" OFF)
option(ENABLE_PGO_USE "Build PGO-optimized MAX version using existing profile data" OFF)
set(PGO_PROFILE_PATH "" CACHE STRING "Path to merged PGO profile data file")

# Common sources
set(SOURCES
    main.cpp
    bh.c
    bh_v1.c
    bh_v2.c
    bh_v3.c
    bh_v4.c
    bh_v5.c
    bh_v6.c
    bh_v7.c
    bh_v8.cpp
    bh_v9.c
    bh_v10.c
    bh_v11.c
    bh_v12.c
    bh_flops_opt.c
    bh_vSim.c
    flop_counter.c
    byte_counter.c
    argparse/argparse.c
    ExactForces3d.c
    brute_wrapper.c
)

# =============================================================================
# ARCHITECTURE DETECTION
# =============================================================================
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)")
    set(IS_ARM TRUE)
    message(STATUS "ARM64 architecture detected")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)")
    set(IS_X86_64 TRUE)
    message(STATUS "x86_64 architecture detected")
else()
    message(STATUS "Architecture: ${CMAKE_SYSTEM_PROCESSOR}")
endif()

# =============================================================================
# COMPILER DETECTION AND BASE FLAGS
# =============================================================================
set(BASE_COMPILE_FLAGS -Wall -Wextra)
set(BASE_LINK_FLAGS)

if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang" OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    # kperf uses variable length arrays (VLAs) which are not standard C++
    list(APPEND BASE_COMPILE_FLAGS -Wno-vla-cxx-extension)
endif()

# =============================================================================
# OPTIMIZATION LEVEL FLAGS
# =============================================================================

# BASE level: no optimization flags + disable vectorization
set(OPT_FLAGS_BASE)
set(LINK_FLAGS_BASE)

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    list(APPEND OPT_FLAGS_BASE -fno-tree-vectorize)
    list(APPEND OPT_FLAGS_OPT -fno-tree-vectorize)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    list(APPEND OPT_FLAGS_BASE -fno-vectorize -fno-slp-vectorize)
    list(APPEND OPT_FLAGS_OPT -fno-vectorize -fno-slp-vectorize)
endif()

# OPT level: -O3 -fno-vectorize
set(OPT_FLAGS_OPT -O3 -DNDEBUG)
set(LINK_FLAGS_OPT)

# MAX level: -O3 -march=native -funroll-loops
set(OPT_FLAGS_MAX -O3 -DNDEBUG -funroll-loops -finline-functions -ffp-contract=fast)
set(LINK_FLAGS_MAX)

# Architecture-specific native flags for MAX
if(IS_ARM)
    if(APPLE)
        list(APPEND OPT_FLAGS_MAX -march=native)
    else()
        list(APPEND OPT_FLAGS_MAX -mcpu=native)
    endif()
elseif(IS_X86_64)
    list(APPEND OPT_FLAGS_MAX -march=native -mtune=native)
else()
    list(APPEND OPT_FLAGS_MAX -march=native)
endif()

# Compiler-specific optimizations for MAX
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    if(IS_X86_64)
        list(APPEND OPT_FLAGS_MAX -mfma -mavx2 -msse4.2)
        list(APPEND OPT_FLAGS_MAX -fgcse-after-reload -fpredictive-commoning)
        list(APPEND OPT_FLAGS_MAX -fipa-cp-clone -floop-interchange)
        list(APPEND OPT_FLAGS_MAX -floop-unroll-and-jam)
    elseif(IS_ARM AND NOT APPLE)
        list(APPEND OPT_FLAGS_MAX -march=armv8-a+crc -mtune=cortex-a57)
    endif()

elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    if(IS_X86_64)
        list(APPEND OPT_FLAGS_MAX -mfma -mavx2 -msse4.2)
        # Enable vectorization for MAX with Clang
    endif()
    list(APPEND OPT_FLAGS_MAX -fvectorize -fslp-vectorize)
endif()

# Link Time Optimization for MAX
list(APPEND OPT_FLAGS_MAX -flto)
list(APPEND LINK_FLAGS_MAX -flto)

# Platform-specific link optimizations for OPT and MAX
if(NOT APPLE)
    list(APPEND LINK_FLAGS_OPT -Wl,-O3 -Wl,--gc-sections -Wl,--strip-all)
    list(APPEND LINK_FLAGS_MAX -Wl,-O3 -Wl,--gc-sections -Wl,--strip-all)
else()
    list(APPEND LINK_FLAGS_OPT -Wl,-dead_strip)
    list(APPEND LINK_FLAGS_MAX -Wl,-dead_strip)
endif()

# =============================================================================
# EXTERNAL DEPENDENCIES SETUP
# =============================================================================

# Linux-specific perf-cpp dependency
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    include(ExternalProject)

    ExternalProject_Add(
        perf-cpp-external
        GIT_REPOSITORY "https://github.com/jmuehlig/perf-cpp"
        GIT_TAG "v0.10.0"
        PREFIX "lib/perf-cpp"
        INSTALL_COMMAND cmake -E echo ""
    )

    include_directories("${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external/include")
    set(PERF_CPP_LIB "${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external-build/libperf-cpp.a")
endif()

# macOS-specific SIMDe dependency
if(APPLE)
    include_directories(/opt/homebrew/include)
endif()

# =============================================================================
# TARGET CREATION FUNCTION
# =============================================================================
function(create_target target_name opt_level enable_flop_counter enable_performance_metrics enable_micro_performance_metrics)
    add_executable(${target_name} ${SOURCES})

    # Apply base flags (common to all targets)
    target_compile_options(${target_name} PRIVATE ${BASE_COMPILE_FLAGS})
    target_link_options(${target_name} PRIVATE ${BASE_LINK_FLAGS})

    # Apply optimization level flags
    if(opt_level STREQUAL "BASE")
        target_compile_options(${target_name} PRIVATE ${OPT_FLAGS_BASE})
        target_link_options(${target_name} PRIVATE ${LINK_FLAGS_BASE})
    elseif(opt_level STREQUAL "OPT")
        target_compile_options(${target_name} PRIVATE ${OPT_FLAGS_OPT})
        target_link_options(${target_name} PRIVATE ${LINK_FLAGS_OPT})
    elseif(opt_level STREQUAL "MAX")
        target_compile_options(${target_name} PRIVATE ${OPT_FLAGS_MAX})
        target_link_options(${target_name} PRIVATE ${LINK_FLAGS_MAX})
    endif()

    # FLOP counter control - applies to all targets based on global option
    if(enable_flop_counter)
        target_compile_definitions(${target_name} PRIVATE ENABLE_FLOP_COUNT)
    endif()

    # Performance metrics control
    if(${enable_performance_metrics})
        target_compile_definitions(${target_name} PRIVATE PERFORMANCE_METRICS)
    endif()

    # Micro performance metrics control
    if(${enable_micro_performance_metrics})
        target_compile_definitions(${target_name} PRIVATE MICRO_PERFORMANCE_METRICS)
    endif()

    # Common settings
    target_include_directories(${target_name} PRIVATE ${PROJECT_SOURCE_DIR})
    target_link_libraries(${target_name} PRIVATE m)

    # Linux-specific dependencies
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        add_dependencies(${target_name} perf-cpp-external)
        target_link_libraries(${target_name} PRIVATE ${PERF_CPP_LIB})
    endif()

    message(STATUS "Created target: ${target_name} (${opt_level}, FLOP: ${enable_flop_counter}, PERF: ${enable_performance_metrics}, MICRO: ${enable_micro_performance_metrics})")
endfunction()

# =============================================================================
# CREATE ALL TARGETS
# =============================================================================

# Determine compiler type for logging
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "Using GCC")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(STATUS "Using Clang")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    message(STATUS "Using Apple Clang")
else()
    message(FATAL_ERROR "Unsupported compiler: ${CMAKE_CXX_COMPILER_ID}")
endif()

# Create targets with suffix based on FLOP counter setting
if(ENABLE_FLOP_COUNTER)
    # BASE optimization level
    create_target(PolarBarnesHut_base_flop BASE ${ENABLE_FLOP_COUNTER} ${ENABLE_PERFORMANCE_METRICS} ${ENABLE_MICRO_PERFORMANCE_METRICS})

    # OPT optimization level
    create_target(PolarBarnesHut_opt_flop OPT ${ENABLE_FLOP_COUNTER} ${ENABLE_PERFORMANCE_METRICS} ${ENABLE_MICRO_PERFORMANCE_METRICS})

    # MAX optimization level
    create_target(PolarBarnesHut_max_flop MAX ${ENABLE_FLOP_COUNTER} ${ENABLE_PERFORMANCE_METRICS} ${ENABLE_MICRO_PERFORMANCE_METRICS})
endif()
# BASE optimization level
create_target(PolarBarnesHut_base BASE NO ${ENABLE_PERFORMANCE_METRICS} ${ENABLE_MICRO_PERFORMANCE_METRICS})

# OPT optimization level
create_target(PolarBarnesHut_opt OPT NO ${ENABLE_PERFORMANCE_METRICS} ${ENABLE_MICRO_PERFORMANCE_METRICS})

# MAX optimization level
create_target(PolarBarnesHut_max MAX NO ${ENABLE_PERFORMANCE_METRICS} ${ENABLE_MICRO_PERFORMANCE_METRICS})

# =============================================================================
# PGO SUPPORT FOR CLANG (MAX VERSION ONLY)
# =============================================================================
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    if(ENABLE_PGO_GENERATE)
        # PGO MAX generation target
        add_executable(PolarBarnesHut_max_pgo_gen ${SOURCES})

        # Apply base and MAX optimization flags
        target_compile_options(PolarBarnesHut_max_pgo_gen PRIVATE ${BASE_COMPILE_FLAGS} ${OPT_FLAGS_MAX})
        target_link_options(PolarBarnesHut_max_pgo_gen PRIVATE ${BASE_LINK_FLAGS} ${LINK_FLAGS_MAX})

        # Add PGO generation flags
        target_compile_options(PolarBarnesHut_max_pgo_gen PRIVATE -fprofile-instr-generate)
        target_link_options(PolarBarnesHut_max_pgo_gen PRIVATE -fprofile-instr-generate)

        # Enable performance metrics (FLOP and micro perf disabled)
        target_compile_definitions(PolarBarnesHut_max_pgo_gen PRIVATE PERFORMANCE_METRICS)

        # Common settings
        target_include_directories(PolarBarnesHut_max_pgo_gen PRIVATE ${PROJECT_SOURCE_DIR})
        target_link_libraries(PolarBarnesHut_max_pgo_gen PRIVATE m)

        # Linux-specific dependencies
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            add_dependencies(PolarBarnesHut_max_pgo_gen perf-cpp-external)
            target_link_libraries(PolarBarnesHut_max_pgo_gen PRIVATE ${PERF_CPP_LIB})
        endif()

        message(STATUS "Created PGO generation target: PolarBarnesHut_max_pgo_gen")
    endif()

    if(ENABLE_PGO_USE)
        # Validate that profile path is provided
        if(NOT PGO_PROFILE_PATH OR NOT EXISTS ${PGO_PROFILE_PATH})
            message(FATAL_ERROR "PGO_PROFILE_PATH must be set to an existing profile data file when ENABLE_PGO_USE=ON")
        endif()

        # PGO MAX optimized target
        add_executable(PolarBarnesHut_max_pgo ${SOURCES})

        # Apply base and MAX optimization flags
        target_compile_options(PolarBarnesHut_max_pgo PRIVATE ${BASE_COMPILE_FLAGS} ${OPT_FLAGS_MAX})
        target_link_options(PolarBarnesHut_max_pgo PRIVATE ${BASE_LINK_FLAGS} ${LINK_FLAGS_MAX})

        # Add PGO use flags
        target_compile_options(PolarBarnesHut_max_pgo PRIVATE -fprofile-instr-use=${PGO_PROFILE_PATH})

        # Enable performance metrics (FLOP and micro perf disabled)
        target_compile_definitions(PolarBarnesHut_max_pgo PRIVATE PERFORMANCE_METRICS)

        # Common settings
        target_include_directories(PolarBarnesHut_max_pgo PRIVATE ${PROJECT_SOURCE_DIR})
        target_link_libraries(PolarBarnesHut_max_pgo PRIVATE m)

        # Linux-specific dependencies
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            add_dependencies(PolarBarnesHut_max_pgo perf-cpp-external)
            target_link_libraries(PolarBarnesHut_max_pgo PRIVATE ${PERF_CPP_LIB})
        endif()

        message(STATUS "Created PGO optimized target: PolarBarnesHut_max_pgo using profile: ${PGO_PROFILE_PATH}")
    endif()
endif()

# =============================================================================
# ASSEMBLY GENERATION (OPTIONAL)
# =============================================================================
if(ENABLE_ASSEMBLY_OUTPUT)
    set(ASM_DUMP_FILES
        bh_v7.c
    )

    # Output directory for .S files
    set(ASM_OUTPUT_DIR ${CMAKE_BINARY_DIR}/asm)
    file(MAKE_DIRECTORY ${ASM_OUTPUT_DIR})

    # Function to generate .S file from source
    function(add_assembly_output input_file opt_level)
        get_filename_component(src_name ${input_file} NAME_WE)
        set(output_file ${ASM_OUTPUT_DIR}/${src_name}_${opt_level}.S)

        # Set flags based on optimization level
        if(opt_level STREQUAL "base")
            set(ASM_FLAGS ${BASE_COMPILE_FLAGS} ${OPT_FLAGS_BASE})
        elseif(opt_level STREQUAL "opt")
            set(ASM_FLAGS ${BASE_COMPILE_FLAGS} ${OPT_FLAGS_OPT})
        elseif(opt_level STREQUAL "max")
            set(ASM_FLAGS ${BASE_COMPILE_FLAGS} ${OPT_FLAGS_MAX})
        endif()

        # Apple-specific SIMDe include
        if(APPLE)
            set(SIMDE_INCLUDE "-I/opt/homebrew/include")
        else()
            set(SIMDE_INCLUDE "")
        endif()

        # Always disable FLOP counting for assembly generation
        add_custom_command(
            OUTPUT ${output_file}
            COMMAND ${CMAKE_C_COMPILER} -S
                -o ${output_file}
                ${CMAKE_CURRENT_SOURCE_DIR}/${input_file}
                -I${PROJECT_SOURCE_DIR}
                ${SIMDE_INCLUDE}
                ${ASM_FLAGS}
                -fverbose-asm -g
            DEPENDS ${input_file}
            COMMENT "Generating assembly for ${input_file} (${opt_level})"
            VERBATIM
        )

        add_custom_target(asm_${src_name}_${opt_level} ALL DEPENDS ${output_file})
    endfunction()

    # Generate assembly for each optimization level
    foreach(src_file IN LISTS ASM_DUMP_FILES)
        add_assembly_output(${src_file} base)
        add_assembly_output(${src_file} opt)
        add_assembly_output(${src_file} max)
    endforeach()
endif()

# =============================================================================
# BUILD SUMMARY
# =============================================================================
message(STATUS "=== Build Configuration Summary ===")
message(STATUS "Architecture: ${CMAKE_SYSTEM_PROCESSOR}")
message(STATUS "Compiler: ${CMAKE_CXX_COMPILER_ID}")
message(STATUS "FLOP Counter: ${ENABLE_FLOP_COUNTER}")
message(STATUS "Performance Metrics: ${ENABLE_PERFORMANCE_METRICS}")
message(STATUS "Micro Performance Metrics: ${ENABLE_MICRO_PERFORMANCE_METRICS}")
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(STATUS "PGO Generate (MAX): ${ENABLE_PGO_GENERATE}")
    message(STATUS "PGO Use (MAX): ${ENABLE_PGO_USE}")
    if(ENABLE_PGO_USE)
        message(STATUS "PGO Profile Path: ${PGO_PROFILE_PATH}")
    endif()
endif()
message(STATUS "")
message(STATUS "Created 3 targets:")
if(ENABLE_FLOP_COUNTER)
    message(STATUS "  - PolarBarnesHut_base_flop (no optimization, vectorization disabled)")
    message(STATUS "  - PolarBarnesHut_opt_flop (-O3, vectorization disabled)")
    message(STATUS "  - PolarBarnesHut_max_flop (-O3 -march=native, ...)")
endif()
message(STATUS "  - PolarBarnesHut_base (no optimization, vectorization disabled)")
message(STATUS "  - PolarBarnesHut_opt (-O3, vectorization disabled)")
message(STATUS "  - PolarBarnesHut_max (-O3 -march=native, ...)")
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND (ENABLE_PGO_GENERATE OR ENABLE_PGO_USE))
    message(STATUS "")
    if(ENABLE_PGO_GENERATE)
        message(STATUS "PGO Generation target:")
        message(STATUS "  - PolarBarnesHut_max_pgo_gen")
    endif()
    if(ENABLE_PGO_USE)
        message(STATUS "PGO Optimized target:")
        message(STATUS "  - PolarBarnesHut_max_pgo")
    endif()
endif()
message(STATUS "")
if(ENABLE_ASSEMBLY_OUTPUT)
    message(STATUS "Assembly output enabled in: ${ASM_OUTPUT_DIR}")
endif()
message(STATUS "===================================")
