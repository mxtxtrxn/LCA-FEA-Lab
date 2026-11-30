// tests/test_elements.cpp
//
// Physical verification of src/elements.hpp (Hex8 shape functions,
// isoparametric Jacobian, Gauss quadrature):
//   1. Partition of unity and its derivative (sum_a N_a = 1, sum_a dN_a = 0).
//   2. Kronecker delta property (N_a is 1 at its own node, 0 at the rest).
//   3. Gauss quadrature exactness on known polynomials.
//   4. Element volume for an axis-aligned box, against the closed form.
//   5. Element volume for a genuinely distorted (but convex) hexahedron,
//      cross-checked against an independent tetrahedron decomposition --
//      not just re-deriving the same Jacobian formula a second way.

#include "doctest.h"
#include "elements.hpp"

#include <cmath>

using namespace lca::fea;

namespace {
constexpr double kTol = 1e-12;

/// Volume of a tetrahedron from its 4 vertices: (1/6)|det[v1-v0,v2-v0,v3-v0]|.
double tetVolume(const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& v3) {
  Mat3 M;
  M.col(0) = v1 - v0;
  M.col(1) = v2 - v0;
  M.col(2) = v3 - v0;
  return std::abs(M.determinant()) / 6.0;
}

/// Independent cross-check for hex8Volume: decompose the hexahedron into 6
/// tetrahedra by coning node 0 over the 3 faces that do not contain it
/// (top: 4,5,6,7; back: 3,2,6,7; right: 1,2,6,5), each split into 2
/// triangles. Valid for any CONVEX hexahedron (standard "star-shaped from a
/// vertex" decomposition); verified by hand against a unit cube (sums to
/// exactly 1.0, see the chat record for this step) before being used here.
double hexVolumeByTetDecomposition(const std::array<Vec3, 8>& X) {
  static constexpr int tets[6][4] = {{0, 4, 5, 6}, {0, 4, 6, 7}, {0, 3, 2, 6},
                                      {0, 3, 6, 7}, {0, 1, 2, 6}, {0, 1, 6, 5}};
  double total = 0.0;
  for (const auto& t : tets) {
    total += tetVolume(X[t[0]], X[t[1]], X[t[2]], X[t[3]]);
  }
  return total;
}

/// An axis-aligned box of dimensions Lx*Ly*Lz, nodes in hex8::kNaturalCoords
/// order (bottom 0-1-2-3, top 4-5-6-7 directly above).
std::array<Vec3, 8> boxNodes(double Lx, double Ly, double Lz) {
  return {
      Vec3(0, 0, 0),   Vec3(Lx, 0, 0),  Vec3(Lx, Ly, 0),  Vec3(0, Ly, 0),
      Vec3(0, 0, Lz),  Vec3(Lx, 0, Lz), Vec3(Lx, Ly, Lz), Vec3(0, Ly, Lz),
  };
}

}  // namespace

TEST_CASE("Hex8 shape functions: partition of unity, everywhere, including off-node points") {
  const std::vector<std::array<double, 3>> samplePoints = {
      {0.0, 0.0, 0.0},    {0.3, -0.4, 0.6},  {0.99, 0.99, 0.99},
      {-0.7, 0.2, -0.95}, {1.0, -1.0, 1.0},  {-1.0, -1.0, -1.0},
  };
  for (const auto& p : samplePoints) {
    const auto N = hex8::shapeFunctions(p[0], p[1], p[2]);
    CHECK(N.sum() == doctest::Approx(1.0).epsilon(kTol));
  }
}

TEST_CASE("Hex8 shape functions: gradient partition of unity (sum of gradients is zero)") {
  // sum_a N_a = 1 (a constant) everywhere, so sum_a grad(N_a) = 0 everywhere
  // too -- this is exactly what guarantees a rigid-body translation produces
  // zero strain in the assembled element (no spurious self-straining).
  const std::vector<std::array<double, 3>> samplePoints = {
      {0.0, 0.0, 0.0}, {0.3, -0.4, 0.6}, {0.8, 0.1, -0.5},
  };
  for (const auto& p : samplePoints) {
    const auto dN = hex8::shapeFunctionNaturalGradients(p[0], p[1], p[2]);
    const Eigen::Vector3d colSums = dN.colwise().sum();
    CHECK(colSums.norm() < kTol);
  }
}

TEST_CASE("Hex8 shape functions: Kronecker delta property at the 8 nodes") {
  for (int a = 0; a < 8; ++a) {
    const auto& c = hex8::kNaturalCoords[a];
    const auto N = hex8::shapeFunctions(c[0], c[1], c[2]);
    for (int b = 0; b < 8; ++b) {
      const double expected = (a == b) ? 1.0 : 0.0;
      CHECK(N(b) == doctest::Approx(expected).epsilon(kTol));
    }
  }
}

TEST_CASE("Gauss quadrature: 2-point rule integrates polynomials up to degree 3 exactly") {
  const auto rule = hex8GaussRule(2);
  REQUIRE(rule.size() == 8);

  // integral over [-1,1]^3 of xi^p * eta^q * zeta^r: zero if any exponent is
  // odd (symmetric interval), else product of 1D integrals
  // int_{-1}^{1} x^n dx = 2/(n+1) for even n.
  auto integral1D = [](int n) { return (n % 2 == 1) ? 0.0 : 2.0 / (n + 1); };

  auto quadratureIntegral = [&](int p, int q, int r) {
    double sum = 0.0;
    for (const auto& gp : rule) {
      sum += gp.weight * std::pow(gp.xi.x(), p) * std::pow(gp.xi.y(), q) * std::pow(gp.xi.z(), r);
    }
    return sum;
  };

  const std::vector<std::array<int, 3>> monomials = {
      {0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}, {0, 2, 0}, {0, 0, 3}, {1, 1, 1}, {2, 1, 0},
  };
  for (const auto& m : monomials) {
    const double exact = integral1D(m[0]) * integral1D(m[1]) * integral1D(m[2]);
    const double approx = quadratureIntegral(m[0], m[1], m[2]);
    CHECK(approx == doctest::Approx(exact).epsilon(1e-12));
  }
}

TEST_CASE("Hex8 element volume: axis-aligned box matches Lx*Ly*Lz exactly") {
  const double Lx = 2.0, Ly = 1.5, Lz = 0.8;
  const auto X = boxNodes(Lx, Ly, Lz);
  const double V = hex8Volume(X);
  CHECK(V == doctest::Approx(Lx * Ly * Lz).epsilon(1e-10));

  // Also check with reduced (1-point) integration: for an axis-aligned box
  // the Jacobian is CONSTANT over the element, so even 1-point integration
  // must be exact here too (the difference only shows up for a distorted,
  // non-constant-Jacobian element -- see the next test).
  const double Vreduced = hex8Volume(X, /*pointsPerDirection=*/1);
  CHECK(Vreduced == doctest::Approx(Lx * Ly * Lz).epsilon(1e-10));
}

TEST_CASE("Hex8 element volume on a skewed (sheared) parallelepiped matches an independent "
          "tetrahedron-decomposition volume") {
  // An AFFINE map of the reference cube (linear transform + translation) --
  // here a shear plus a non-uniform stretch -- keeps every face planar, so
  // the flat-faced tetrahedron decomposition and the trilinear isoparametric
  // map agree exactly (and the Jacobian, while non-diagonal, is still
  // CONSTANT over the element: affine maps have constant Jacobian).
  const Mat3 shearStretch = (Mat3() << 1.4, 0.3, 0.0, 0.0, 0.9, 0.2, 0.0, 0.0, 1.1).finished();
  std::array<Vec3, 8> X;
  for (int a = 0; a < 8; ++a) {
    const auto& c = hex8::kNaturalCoords[a];
    // map the [-1,1]^3 reference node to [0,1]^3 first, then apply the shear/stretch
    X[a] = shearStretch * Vec3(0.5 * (c[0] + 1.0), 0.5 * (c[1] + 1.0), 0.5 * (c[2] + 1.0));
  }

  const double Vquadrature = hex8Volume(X);
  const double Vtet = hexVolumeByTetDecomposition(X);
  const double Vexact = std::abs(shearStretch.determinant());  // volume scaling of a linear map

  CHECK(Vquadrature == doctest::Approx(Vtet).epsilon(1e-10));
  CHECK(Vquadrature == doctest::Approx(Vexact).epsilon(1e-10));
}

TEST_CASE("Hex8 element volume on a genuinely twisted (non-planar-face) hexahedron is already "
          "converged at 2-point (\"full\") integration") {
  // Move ONE corner independently: this breaks planarity of the 3 faces
  // meeting at that corner, so the trilinear isoparametric map's faces
  // become genuinely curved (ruled) surfaces, not flat quadrilaterals.
  //
  // IMPORTANT, and the reason this test does NOT use the tet-decomposition
  // cross-check above: a flat-faced tetrahedron decomposition measures the
  // volume of a DIFFERENT solid once the hex is twisted like this (straight
  // edges / planar faces) than what the trilinear map actually encloses
  // (ruled, non-planar faces) -- they are not expected to agree, and an
  // earlier draft of this test (see the chat record for this step) wrongly
  // used that comparison and failed, not because of a bug, but because the
  // two methods were measuring two different shapes. The correct way to
  // verify quadrature correctness here is checking convergence IN
  // QUADRATURE ORDER on the trilinear map's own integral, which is exactly
  // what this test does.
  std::array<Vec3, 8> X = boxNodes(1.0, 1.0, 1.0);
  X[6] = Vec3(1.2, 1.15, 1.1);  // twist node 7 (top-back-right corner) off-diagonal

  const double V1 = hex8Volume(X, /*pointsPerDirection=*/1);
  const double V2 = hex8Volume(X, /*pointsPerDirection=*/2);
  const double V3 = hex8Volume(X, /*pointsPerDirection=*/3);

  CHECK(V2 == doctest::Approx(V1).epsilon(1e-10));  // even 1-point already agrees...
  CHECK(V3 == doctest::Approx(V2).epsilon(1e-10));  // ...and 3-point adds nothing: converged.

  // Sanity: this element is NOT a simple box, so its volume should visibly
  // differ from the undistorted unit cube's volume of 1.0 -- confirms the
  // test is exercising something nontrivial, not just agreeing trivially.
  CHECK(std::abs(V2 - 1.0) > 0.05);
}

TEST_CASE("computeHex8Geometry rejects a degenerate/inverted element") {
  // Collapse the element to zero thickness in z: a degenerate, zero-volume
  // hexahedron should be reported as an error, not silently integrated.
  std::array<Vec3, 8> X = boxNodes(1.0, 1.0, 0.0);
  CHECK_THROWS_AS(computeHex8Geometry(X, 0.0, 0.0, 0.0), std::runtime_error);
}
