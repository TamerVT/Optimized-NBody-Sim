#include <gtest/gtest.h>
extern "C" {
    #include "bh.h"   // must declare: double distance(...);
}

// zero‐distance case
TEST(DistanceTest, Zero) {
    EXPECT_DOUBLE_EQ(distance(0.0, 0.0, 0.0,
                              0.0, 0.0, 0.0),
                     0.0);
}

// unit steps along axes
TEST(DistanceTest, AxisAligned) {
    EXPECT_DOUBLE_EQ(distance(1.0, 2.0, 3.0,
                              2.0, 2.0, 3.0),
                     1.0);
    EXPECT_DOUBLE_EQ(distance(5.0, 5.0, 5.0,
                              5.0, 6.0, 5.0),
                     1.0);
}

// a Pythagorean triple in 3D
TEST(DistanceTest, GeneralPythagoras) {
    // (1,2,2) − (4,6,7) = (−3,−4,−5) → sqrt(9+16+25)=sqrt(50)
    double d = distance(1.0, 2.0, 2.0,
                        4.0, 6.0, 7.0);
    EXPECT_DOUBLE_EQ(d, std::sqrt(50.0));
}
