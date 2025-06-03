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
    bh_blocked_trig_simple.c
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

# Add compile options for all targets
add_compile_options("$<$<CONFIG:Debug>:-g;-O0>")
add_compile_options("$<$<CONFIG:Release>:-O3>")


# Include directories
target_include_directories(PolarBarnesHut PRIVATE ${PROJECT_SOURCE_DIR})
target_include_directories(PolarBarnesHut_flop PRIVATE ${PROJECT_SOURCE_DIR})


# Optionally, you can specify compiler flags or link libraries here if needed
target_link_libraries(PolarBarnesHut PRIVATE m)
target_link_libraries(PolarBarnesHut_flop PRIVATE m)


# Detect the compiler and set appropriate flags
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "Using GCC")
    # Set GCC-specific flags here if needed
    target_compile_options(PolarBarnesHut PRIVATE
        -fno-tree-vectorize
        -march=native
    )
    target_compile_options(PolarBarnesHut_flop PRIVATE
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
    target_compile_options(PolarBarnesHut_flop PRIVATE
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
    target_compile_options(PolarBarnesHut_flop PRIVATE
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

    add_custom_command(
        OUTPUT ${output_file}
        COMMAND ${CMAKE_C_COMPILER} -DDISABLE_FLOP_COUNT -S
            -o ${output_file}
            ${CMAKE_CURRENT_SOURCE_DIR}/${input_file}
            -I${PROJECT_SOURCE_DIR}
            ${SIMDE_INCLUDE}
            -O3 -march=native -fno-tree-vectorize -fverbose-asm -g
        DEPENDS ${input_file}
        COMMENT "Generating assembly for ${input_file}"
        VERBATIM
    )

    add_custom_target(asm_${src_name} ALL DEPENDS ${output_file})
endfunction()


# Call the function for each file
foreach(src_file IN LISTS ASM_DUMP_FILES)
    add_assembly_output(${src_file})
endforeach()
