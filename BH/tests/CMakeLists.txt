cmake_minimum_required(VERSION 3.10)
# Find GoogleTest
find_package(GTest REQUIRED)
include_directories(${GTEST_INCLUDE_DIRS} ${PROJECT_SOURCE_DIR})

# Build the test executable
add_executable(bh_unit_tests
    test_distance.cpp
)

# Link against your core library and GTest
target_link_libraries(bh_unit_tests PRIVATE
    bh_core
    GTest::gtest_main
)

# Register the test with CTest
add_test(
    NAME DistanceTest
    COMMAND bh_unit_tests
)
