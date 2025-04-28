cmake_minimum_required(VERSION 3.10)

# Set the project name and version
project(PolarBarnesHut VERSION 1.0)

# Specify the C standard
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED True)

# Add the executable
add_executable(PolarBarnesHut main.c bh.c)

# Include directories
target_include_directories(PolarBarnesHut PRIVATE ${PROJECT_SOURCE_DIR})

# Optionally, you can specify compiler flags or link libraries here if needed
# target_link_libraries(PolarBarnesHut PRIVATE ...)
