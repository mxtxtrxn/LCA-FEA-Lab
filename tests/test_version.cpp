// tests/test_version.cpp
//
// Skeleton sanity check only (CMake step, before any physics): proves the
// static library target builds and links, and that the vendored Eigen
// headers are reachable from the test executable's include path.

#include "doctest.h"
#include "version.hpp"
#include <Eigen/Dense>

TEST_CASE("skeleton: library version string is non-empty") {
  CHECK_FALSE(lca::fea::version().empty());
}

TEST_CASE("skeleton: vendored Eigen is reachable and does basic linear algebra correctly") {
  Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
  CHECK(I.determinant() == doctest::Approx(1.0));
  CHECK(I.trace() == doctest::Approx(3.0));
}
