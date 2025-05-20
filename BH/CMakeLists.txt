cmake_minimum_required(VERSION 3.10)
project(PolarBarnesHut VERSION 1.0 LANGUAGES C CXX)

# C and C++ standards
set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED True)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Add SIMDe
include(FetchContent)
FetchContent_Declare(
    simde
    GIT_REPOSITORY https://github.com/simd-everywhere/simde.git
    GIT_TAG v0.7.6
)
FetchContent_MakeAvailable(simde)

# 1) Build the Barnes–Hut core as a static library
add_library(bh_core STATIC
    bh.c
    flop_counter.c
    argparse/argparse.c
)
# Make headers in the project root available to consumers
target_include_directories(bh_core PUBLIC
    ${PROJECT_SOURCE_DIR}
    ${simde_SOURCE_DIR}
)

# 2) Build the main executable and link against bh_core
add_executable(PolarBarnesHut
    main.cpp
)
target_link_libraries(PolarBarnesHut PRIVATE
    bh_core
    m              # math library
)

# 3) On Linux, fetch and link perf-cpp for performance metrics
if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
    include(ExternalProject)
    ExternalProject_Add(
        perf-cpp-external
        GIT_REPOSITORY "https://github.com/jmuehlig/perf-cpp"
        GIT_TAG        "v0.10.0"
        PREFIX         "${CMAKE_BINARY_DIR}/lib/perf-cpp"
        INSTALL_COMMAND cmake -E echo ""
    )
    # Include perf-cpp headers
    include_directories(
        "${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external/include"
    )
    # Ensure we build perf-cpp before our executable
    add_dependencies(PolarBarnesHut perf-cpp-external)
    # Link the perf-cpp static library
    target_link_libraries(PolarBarnesHut PRIVATE
        "${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external-build/libperf-cpp.a"
    )
endif()

# 4) Default build type
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build" FORCE)
endif()

# 5) Compile options per configuration
add_compile_options("$<$<CONFIG:Debug>:-g;-O0>")
add_compile_options("$<$<CONFIG:Release>:-O3>")

# 6) Compiler‐specific flags
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "Using GCC")
    target_compile_options(bh_core PRIVATE
        -fno-tree-vectorize
        -march=native
    )
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(STATUS "Using Clang")
    target_compile_options(bh_core PRIVATE
        -fno-vectorize
        -fno-slp-vectorize
    )
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    message(STATUS "Using Apple Clang")
    target_compile_options(bh_core PRIVATE
        -fno-vectorize
        -fno-slp-vectorize
        -march=native
    )
else()
    message(FATAL_ERROR "Unsupported compiler: ${CMAKE_CXX_COMPILER_ID}")
endif()

# 7) Extra warnings
add_compile_options(-Wall -Wextra)

# 8) Export compile_commands.json for IDEs
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# 9) Enable testing and pull in the tests/ subdirectory
enable_testing()
find_package(GTest REQUIRED)
include_directories(${GTEST_INCLUDE_DIRS})
add_subdirectory(tests)
