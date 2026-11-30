// tests/test_kinematics.cpp
//
// Physical verification of src/kinematics.hpp against closed-form values
// that can be checked by hand. No randomness, no seeds needed: every case
// here has an exact analytical answer.

#include "doctest.h"
#include "kinematics.hpp"

#include <cmath>

using namespace lca::fea;

namespace {
constexpr double kTol = 1e-12;
}

TEST_CASE("identity deformation: F = I gives C = I, J = 1, I1 = 3, I4 = 1") {
  const Mat3 F = Mat3::Identity();
  const Vec3 a0{1.0, 0.0, 0.0};

  const KinematicState k = computeKinematics(F, a0);

  CHECK(k.C.isApprox(Mat3::Identity(), kTol));
  CHECK(k.J == doctest::Approx(1.0).epsilon(kTol));
  CHECK(k.I1 == doctest::Approx(3.0).epsilon(kTol));
  CHECK(k.I4 == doctest::Approx(1.0).epsilon(kTol));

  // Fibre direction should not matter for an undeformed body: any unit a0
  // still gives I4 = |a0|^2 = 1.
  const Vec3 a0_y{0.0, 1.0, 0.0};
  CHECK(fourthInvariant(k.C, a0_y) == doctest::Approx(1.0).epsilon(kTol));
}

TEST_CASE("uniaxial stretch along e1: F = diag(lambda, 1, 1)") {
  const double lambda = 1.3;
  Mat3 F = Mat3::Identity();
  F(0, 0) = lambda;

  const Vec3 a0_axial{1.0, 0.0, 0.0};
  const KinematicState k_axial = computeKinematics(F, a0_axial);

  // C = diag(lambda^2, 1, 1)
  Mat3 C_expected = Mat3::Identity();
  C_expected(0, 0) = lambda * lambda;
  CHECK(k_axial.C.isApprox(C_expected, kTol));

  // J = det F = lambda (uniaxial stretch is NOT volume preserving on its own)
  CHECK(k_axial.J == doctest::Approx(lambda).epsilon(kTol));

  // I1 = tr(C) = lambda^2 + 2
  CHECK(k_axial.I1 == doctest::Approx(lambda * lambda + 2.0).epsilon(kTol));

  // Fibre aligned with the stretch direction: I4 = lambda^2 (squared fibre stretch)
  CHECK(k_axial.I4 == doctest::Approx(lambda * lambda).epsilon(kTol));

  // Fibre transverse to the stretch direction: I4 = 1 (unstretched)
  const Vec3 a0_transverse{0.0, 1.0, 0.0};
  const double I4_transverse = fourthInvariant(k_axial.C, a0_transverse);
  CHECK(I4_transverse == doctest::Approx(1.0).epsilon(kTol));
}

TEST_CASE("pure volumetric dilation: F = lambda * I") {
  const double lambda = 1.1;
  const Mat3 F = lambda * Mat3::Identity();

  const KinematicState k = computeKinematics(F);

  // C = lambda^2 I
  CHECK(k.C.isApprox(lambda * lambda * Mat3::Identity(), kTol));

  // J = det F = lambda^3 for isotropic scaling in 3D
  CHECK(k.J == doctest::Approx(lambda * lambda * lambda).epsilon(kTol));

  // I1 = 3 lambda^2
  CHECK(k.I1 == doctest::Approx(3.0 * lambda * lambda).epsilon(kTol));

  // Isotropic dilation: every direction stretches the same, I4 = lambda^2
  // regardless of a0's orientation.
  const Vec3 a0_diag = Vec3(1.0, 1.0, 1.0).normalized();
  CHECK(fourthInvariant(k.C, a0_diag) == doctest::Approx(lambda * lambda).epsilon(kTol));
}

TEST_CASE("simple shear is volume-preserving: J = 1 for any shear amount") {
  // F = I + gamma * e1 (x) e2, i.e. x1' = X1 + gamma*X2, x2'=X2, x3'=X3.
  const double gamma = 0.75;
  Mat3 F = Mat3::Identity();
  F(0, 1) = gamma;

  const double J = volumeRatio(F);
  CHECK(J == doctest::Approx(1.0).epsilon(kTol));

  // But the body is still distorted: I1 = tr(F^T F) = 3 + gamma^2 > 3.
  const Mat3 C = rightCauchyGreen(F);
  CHECK(firstInvariant(C) == doctest::Approx(3.0 + gamma * gamma).epsilon(kTol));
}

TEST_CASE("isochoric invariants: pure dilation has I1_bar = 3, I4_bar = 1 (no distortion)") {
  // A pure volume change carries zero isochoric/distortional content by
  // construction: stripping out the J^(-2/3) volumetric scale should leave
  // exactly the undeformed values, for ANY fibre direction.
  const double lambda = 1.15;
  const Mat3 F = lambda * Mat3::Identity();
  const Vec3 a0 = Vec3(1.0, 1.0, 1.0).normalized();

  const KinematicState k = computeKinematics(F, a0);

  CHECK(k.J == doctest::Approx(lambda * lambda * lambda).epsilon(kTol));
  CHECK(k.I1_bar == doctest::Approx(3.0).epsilon(1e-10));
  CHECK(k.I4_bar == doctest::Approx(1.0).epsilon(1e-10));
}

TEST_CASE("isochoric invariants: uniaxial stretch has I1_bar, I4_bar strictly between "
          "the undeformed and the raw (undecoupled) values") {
  const double lambda = 1.3;
  Mat3 F = Mat3::Identity();
  F(0, 0) = lambda;
  const Vec3 a0{1.0, 0.0, 0.0};

  const KinematicState k = computeKinematics(F, a0);

  // J = lambda here (only one axis stretched), so I1_bar = lambda^(-2/3) * I1.
  const double expectedI1Bar = std::pow(lambda, -2.0 / 3.0) * (lambda * lambda + 2.0);
  const double expectedI4Bar = std::pow(lambda, -2.0 / 3.0) * (lambda * lambda);
  CHECK(k.I1_bar == doctest::Approx(expectedI1Bar).epsilon(kTol));
  CHECK(k.I4_bar == doctest::Approx(expectedI4Bar).epsilon(kTol));

  // Genuine distortion (not a pure dilation), so the isochoric invariants
  // must differ from both the undeformed state and the raw invariants.
  CHECK(k.I1_bar != doctest::Approx(3.0));
  CHECK(k.I1_bar != doctest::Approx(k.I1));
  CHECK(k.I4_bar != doctest::Approx(1.0));
  CHECK(k.I4_bar != doctest::Approx(k.I4));
}

TEST_CASE("isochoric invariants: simple shear already has J = 1, so I1_bar = I1 exactly") {
  Mat3 F = Mat3::Identity();
  F(0, 1) = 0.5;
  const KinematicState k = computeKinematics(F);

  REQUIRE(k.J == doctest::Approx(1.0).epsilon(kTol));
  CHECK(k.I1_bar == doctest::Approx(k.I1).epsilon(kTol));  // J^(-2/3) = 1 when J = 1
}

TEST_CASE("fourthInvariant rejects a ~zero fibre direction") {
  const Mat3 C = Mat3::Identity();
  const Vec3 degenerate{0.0, 0.0, 0.0};
  CHECK_THROWS_AS(fourthInvariant(C, degenerate), std::invalid_argument);
}
