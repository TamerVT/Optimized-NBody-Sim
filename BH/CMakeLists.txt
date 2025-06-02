cmake_minimum_required(VERSION 3.10)

# Set the project name and version
project(PolarBarnesHut VERSION 1.0 LANGUAGES C CXX)
set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED True)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# so Zed picks up external libraries, creates compile_commands.json
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# Optionally turn flop counting on/off for the second target
# (the first target always has counting enabled)
option(ENABLE_FLOP_COUNTER "Enable FLOP counter in build" ON)

# Common list of sources
set(SOURCES
    main.cpp
    bh.c
    bh_blocked_traversal.c
    bh_simde.c
    flop_counter.c
    argparse/argparse.c
    ExactForces3d.c
    brute_wrapper.c
)

# ====== Target A: with flop counting ======
add_executable(PolarBarnesHut_flop ${SOURCES})

# ====== Target B: without flop counting ======
add_executable(PolarBarnesHut ${SOURCES})
# inject macro to turn FLOP(...) into a no-op
target_compile_definitions(PolarBarnesHut PRIVATE DISABLE_FLOP_COUNT)


if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
    include(ExternalProject)

    ExternalProject_Add(
    perf-cpp-external
    GIT_REPOSITORY "https://github.com/jmuehlig/perf-cpp"
    GIT_TAG "v0.10.0"
    PREFIX "lib/perf-cpp"
    INSTALL_COMMAND cmake -E echo ""
    )

    # Set the include directory for the external project
    include_directories("${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external/include")

    # Ensure the external project is downloaded before the main target
    add_dependencies(PolarBarnesHut perf-cpp-external)
    add_dependencies(PolarBarnesHut_flop perf-cpp-external)

    target_link_libraries(PolarBarnesHut PRIVATE "${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external-build/libperf-cpp.a")
    target_link_libraries(PolarBarnesHut_flop PRIVATE "${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external-build/libperf-cpp.a")

endif()

# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build (Release or Debug)" FORCE)
endif()

# Detect architecture for SIMD optimizations
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)")
    set(IS_ARM TRUE)
    message(STATUS "ARM64 architecture detected - enabling NEON optimizations")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)")
    set(IS_X86_64 TRUE)
    message(STATUS "x86_64 architecture detected - enabling AVX optimizations")
else()
    message(STATUS "Architecture: ${CMAKE_SYSTEM_PROCESSOR}")
endif()

# Set architecture-specific native optimization flags
if(IS_ARM)
    if(APPLE)
        set(NATIVE_ARCH_FLAGS "-march=native")
    else()
        set(NATIVE_ARCH_FLAGS "-mcpu=native")
    endif()
elseif(IS_X86_64)
    set(NATIVE_ARCH_FLAGS "-march=native -mtune=native")
else()
    set(NATIVE_ARCH_FLAGS "-march=native")
endif()

# Enhanced compile options with aggressive Release optimizations
add_compile_options("$<$<CONFIG:Debug>:-g;-O0>")
add_compile_options("$<$<CONFIG:Release>:-O3;-DNDEBUG;-ffast-math;-funroll-loops;-finline-functions;-fomit-frame-pointer;${NATIVE_ARCH_FLAGS}>")

# Add Link Time Optimization for Release builds
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
    # Alternative LTO flags if IPO doesn't work
    add_compile_options(-flto)
    add_link_options(-flto)
endif()

# Include directories
target_include_directories(PolarBarnesHut PRIVATE ${PROJECT_SOURCE_DIR})
target_include_directories(PolarBarnesHut_flop PRIVATE ${PROJECT_SOURCE_DIR})

# Enhanced linking with optimization flags
target_link_libraries(PolarBarnesHut PRIVATE m)
target_link_libraries(PolarBarnesHut_flop PRIVATE m)

# Add Release-specific link optimizations
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    if(NOT APPLE)
        target_link_options(PolarBarnesHut PRIVATE -Wl,-O3 -Wl,--gc-sections -Wl,--strip-all)
        target_link_options(PolarBarnesHut_flop PRIVATE -Wl,-O3 -Wl,--gc-sections -Wl,--strip-all)
    else()
        # macOS-specific optimizations
        target_link_options(PolarBarnesHut PRIVATE -Wl,-dead_strip)
        target_link_options(PolarBarnesHut_flop PRIVATE -Wl,-dead_strip)
    endif()
endif()

# Detect the compiler and set appropriate flags
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "Using GCC")

    # Base flags - disable auto-vectorization for manual SIMD control
    set(GCC_BASE_FLAGS -fno-tree-vectorize)

    # Architecture-specific Release optimizations for GCC
    if(IS_ARM)
        set(GCC_RELEASE_FLAGS
            -mfp16-format=ieee
        )
        # Add NEON flags if not using native
        if(NOT APPLE)
            list(APPEND GCC_RELEASE_FLAGS -mfpu=neon-fp-armv8)
        endif()
    elseif(IS_X86_64)
        set(GCC_RELEASE_FLAGS
            -mfma
            -mavx2
            -msse4.2
            -fgcse-after-reload
            -ftree-loop-vectorize
            -ftree-slp-vectorize
            -fvect-cost-model=dynamic
            -fpredictive-commoning
            -fipa-cp-clone
            -floop-interchange
            -floop-unroll-and-jam
        )
    endif()

    target_compile_options(PolarBarnesHut PRIVATE ${GCC_BASE_FLAGS})
    target_compile_options(PolarBarnesHut_flop PRIVATE ${GCC_BASE_FLAGS})

    # Add Release optimizations
    if(GCC_RELEASE_FLAGS)
        target_compile_options(PolarBarnesHut PRIVATE "$<$<CONFIG:Release>:${GCC_RELEASE_FLAGS}>")
        target_compile_options(PolarBarnesHut_flop PRIVATE "$<$<CONFIG:Release>:${GCC_RELEASE_FLAGS}>")
    endif()

elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(STATUS "Using Clang")

    set(CLANG_BASE_FLAGS
        -fno-vectorize
        -fno-slp-vectorize
    )

    if(IS_ARM)
        set(CLANG_RELEASE_FLAGS
            -mfp16-format=ieee
        )
        # For non-Apple ARM, we rely on -mcpu=native set globally
    elseif(IS_X86_64)
        set(CLANG_RELEASE_FLAGS
            -mfma
            -mavx2
            -msse4.2
            -fvectorize
            -fslp-vectorize
            -funroll-loops
        )
    endif()

    target_compile_options(PolarBarnesHut PRIVATE ${CLANG_BASE_FLAGS})
    target_compile_options(PolarBarnesHut_flop PRIVATE ${CLANG_BASE_FLAGS})

    if(CLANG_RELEASE_FLAGS)
        target_compile_options(PolarBarnesHut PRIVATE "$<$<CONFIG:Release>:${CLANG_RELEASE_FLAGS}>")
        target_compile_options(PolarBarnesHut_flop PRIVATE "$<$<CONFIG:Release>:${CLANG_RELEASE_FLAGS}>")
    endif()

elseif (CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    message(STATUS "Using Apple Clang")

    set(APPLE_CLANG_BASE_FLAGS
        -fno-vectorize
        -fno-slp-vectorize
    )

    if(IS_ARM)
        # Apple Clang supports -march=native on Apple Silicon
        set(APPLE_CLANG_RELEASE_FLAGS
            # -march=native is already set globally
        )
    elseif(IS_X86_64)
        set(APPLE_CLANG_RELEASE_FLAGS
            -mfma
            -mavx2
            -msse4.2
            -fvectorize
            -fslp-vectorize
            -funroll-loops
        )
    endif()

    target_compile_options(PolarBarnesHut PRIVATE ${APPLE_CLANG_BASE_FLAGS})
    target_compile_options(PolarBarnesHut_flop PRIVATE ${APPLE_CLANG_BASE_FLAGS})

    if(APPLE_CLANG_RELEASE_FLAGS)
        target_compile_options(PolarBarnesHut PRIVATE "$<$<CONFIG:Release>:${APPLE_CLANG_RELEASE_FLAGS}>")
        target_compile_options(PolarBarnesHut_flop PRIVATE "$<$<CONFIG:Release>:${APPLE_CLANG_RELEASE_FLAGS}>")
    endif()

else()
    message(FATAL_ERROR "Unsupported compiler")
endif()

# Enhanced warning flags
add_compile_options(-Wall -Wextra)

# Release-specific: remove debug info and add performance warnings
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    add_compile_options(-Wno-unused-parameter -Wno-unused-variable)
endif()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Native architecture flags: ${NATIVE_ARCH_FLAGS}")

if(APPLE)
    # Add the include directory for SIMDe headers
    include_directories(/opt/homebrew/include)
endif()

# dump assembly for some files as well
set(ASM_DUMP_FILES
    bh_blocked_traversal.c
)

# Output directory for .S files
set(ASM_OUTPUT_DIR ${CMAKE_BINARY_DIR}/asm)
file(MAKE_DIRECTORY ${ASM_OUTPUT_DIR})

# Function to generate .S file from source
function(add_assembly_output input_file)
    get_filename_component(src_name ${input_file} NAME_WE)
    set(output_file ${ASM_OUTPUT_DIR}/${src_name}.S)

    # Add Apple-specific SIMDe path
    if(APPLE)
        set(SIMDE_INCLUDE "-I/opt/homebrew/include")
    else()
        set(SIMDE_INCLUDE "")
    endif()

    # Enhanced assembly generation with optimization flags
    add_custom_command(
        OUTPUT ${output_file}
        COMMAND ${CMAKE_C_COMPILER} -DDISABLE_FLOP_COUNT -S
            -o ${output_file}
            ${CMAKE_CURRENT_SOURCE_DIR}/${input_file}
            -I${PROJECT_SOURCE_DIR}
            ${SIMDE_INCLUDE}
            -O3 ${NATIVE_ARCH_FLAGS} -fno-tree-vectorize -fverbose-asm -g -gline-tables-only
        DEPENDS ${input_file}
        COMMENT "Generating optimized assembly for ${input_file}"
        VERBATIM
    )

    add_custom_target(asm_${src_name} ALL DEPENDS ${output_file})
endfunction()

# Call the function for each file
foreach(src_file IN LISTS ASM_DUMP_FILES)
    add_assembly_output(${src_file})
endforeach()
