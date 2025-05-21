cmake_minimum_required(VERSION 3.10)

# Set the project name and version
project(PolarBarnesHut VERSION 1.0 LANGUAGES C CXX)
set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED True)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Add the executable
add_executable(PolarBarnesHut main.cpp bh.c bh_blocked_traversal.c bh_simde.c flop_counter.c argparse/argparse.c ExactForces3d.c brute_wrapper.c)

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
    target_link_libraries(PolarBarnesHut PRIVATE "${CMAKE_BINARY_DIR}/lib/perf-cpp/src/perf-cpp-external-build/libperf-cpp.a")

endif()

# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build (Release or Debug)" FORCE)
endif()

# Add compile options for all targets
add_compile_options("$<$<CONFIG:Debug>:-g;-O0>")
add_compile_options("$<$<CONFIG:Release>:-O3>")


# Include directories
target_include_directories(PolarBarnesHut PRIVATE ${PROJECT_SOURCE_DIR})

# Optionally, you can specify compiler flags or link libraries here if needed
target_link_libraries(PolarBarnesHut PRIVATE m)


# Detect the compiler and set appropriate flags
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "Using GCC")
    # Set GCC-specific flags here if needed
    target_compile_options(PolarBarnesHut PRIVATE
        -fno-tree-vectorize
        -march=native
    )
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(STATUS "Using Clang")
    # Set Clang-specific flags
    target_compile_options(PolarBarnesHut PRIVATE
        -fno-vectorize
        -fno-slp-vectorize
    )
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    message(STATUS "Using Apple Clang")
    # Set Apple Clang-specific flags
    target_compile_options(PolarBarnesHut PRIVATE
        -fno-vectorize
        -fno-slp-vectorize
        -march=native
    )
else()
    message(FATAL_ERROR "Unsupported compiler")
endif()

# Add more warnings
add_compile_options(-Wall -Wextra)

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")

# Specify the C standard


if(APPLE)
    # Add the include directory for SIMDe headers
    include_directories(/opt/homebrew/include)
endif()

# so Zed picks up external libraries, creates compile_commands.json
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
