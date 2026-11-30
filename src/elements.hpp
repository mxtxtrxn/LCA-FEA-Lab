// src/elements.hpp
//
// LCA-FEA-Lab -- Phase 2, module 1: isoparametric Hex8 element.
//
// This module is deliberately self-contained: it knows about one element's
// shape functions, its geometric (isoparametric) Jacobian, and Gauss
// quadrature. It does NOT know about a mesh, global DOFs, or assembly --
// those are later Phase 2 modules (src/assembler.hpp, src/solver.hpp),
// built on top of what is verified here. Tet4 is a planned follow-up to
// this same module, not yet implemented.
//
// NAMING CLASH, FLAGGED DELIBERATELY: finite-element literature calls the
// isoparametric mapping's derivative matrix "J" and its determinant "detJ"
// -- the SAME letter Phase 1 uses for the continuum deformation Jacobian
// J = det(F) (see src/kinematics.hpp). These are two unrelated
// quantities: one is a property of the mesh geometry (how natural
// coordinates map to physical ones), the other a property of the
// deformation (how much a material point's volume has changed). To avoid
// any confusion when src/assembler.hpp eventually uses both in the same
// function, this file never uses the bare identifier "J" for anything:
// the isoparametric Jacobian matrix is `dXdXi`, its determinant is
// `detJ_element` (never just `detJ` or `J`), reserving plain `J` entirely
// for kinematics.hpp's continuum meaning.
//
// -----------------------------------------------------------------------
// Hex8 shape functions
//
// Reference domain: (xi, eta, zeta) in [-1, 1]^3. 8 corner nodes at every
// combination of +-1. Trilinear shape functions:
//
//   N_a(xi, eta, zeta) = (1/8)(1 + xi_a*xi)(1 + eta_a*eta)(1 + zeta_a*zeta)
//
// where (xi_a, eta_a, zeta_a) are node a's own natural coordinates (each
// +-1). By construction N_a is 1 at node a and 0 at every other node
// (Kronecker delta property) and sum_a N_a = 1 everywhere (partition of
// unity) -- both are verified in tests/test_elements.cpp, not assumed.
//
// -----------------------------------------------------------------------
// Isoparametric Jacobian
//
// The physical position X(xi,eta,zeta) = sum_a N_a(xi,eta,zeta) * X_a maps
// the reference cube to the (possibly distorted) physical element. Its
// Jacobian matrix and the physical shape-function gradients are:
//
//   dXdXi_ij = d(X_i)/d(xi_j) = sum_a X_a(i) * dN_a/dxi_j
//   dN_a/dX  = (dXdXi)^-T * dN_a/dxi            (chain rule)
//
// detJ_element = det(dXdXi) converts the reference volume element:
// dV = detJ_element * dxi*deta*dzeta. A non-positive detJ_element means an
// inverted or degenerate element and is treated as an error here, not
// silently tolerated.
//
// -----------------------------------------------------------------------
// Gauss-Legendre quadrature
//
// An n-point rule on [-1,1] is exact for polynomials up to degree 2n-1.
// Hex8's shape functions are trilinear (degree <=1 in each of xi,eta,zeta
// separately, degree <=3 in the product sense relevant to a stiffness
// integrand), so the 2-point rule (points +-1/sqrt(3), weight 1 each) is
// the standard "full integration" choice and is exact for the quantities
// this project needs; the 1-point ("reduced") rule is also provided for
// later experimentation but is not the default.

#pragma once

#include "kinematics.hpp"
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace lca::fea {

// ===========================================================================
// Gauss-Legendre quadrature
// ===========================================================================

/// One 1D Gauss-Legendre point/weight on the reference interval [-1, 1].
struct GaussPoint1D {
  double xi;
  double weight;
};

/// n-point Gauss-Legendre rule on [-1, 1]. n=1,2,3 are implemented (2 is
/// the default "full integration" rule for Hex8's trilinear shape
/// functions; 1 and 3 exist to check quadrature-order convergence in
/// tests -- see tests/test_elements.cpp); anything else throws rather than
/// silently returning something else.
inline std::vector<GaussPoint1D> gaussLegendre1D(int n) {
  if (n == 1) {
    return {{0.0, 2.0}};
  }
  if (n == 2) {
    const double a = 1.0 / std::sqrt(3.0);
    return {{-a, 1.0}, {a, 1.0}};
  }
  if (n == 3) {
    const double a = std::sqrt(3.0 / 5.0);
    return {{-a, 5.0 / 9.0}, {0.0, 8.0 / 9.0}, {a, 5.0 / 9.0}};
  }
  throw std::invalid_argument("gaussLegendre1D: only 1-, 2-, and 3-point rules are implemented");
}

/// One 3D Gauss point on the reference cube [-1,1]^3: natural coordinates
/// plus the tensor-product weight.
struct GaussPoint3D {
  Vec3 xi;  // (xi, eta, zeta)
  double weight;
};

/// Tensor-product Gauss rule for a cube reference element (Hex8), with
/// `pointsPerDirection` Gauss points along each of xi, eta, zeta. Default 2
/// (8 points total) is full integration for Hex8's trilinear shape
/// functions; 1 (reduced integration, 1 point) is provided for later use
/// but is not the default.
inline std::vector<GaussPoint3D> hex8GaussRule(int pointsPerDirection = 2) {
  const std::vector<GaussPoint1D> rule1D = gaussLegendre1D(pointsPerDirection);
  std::vector<GaussPoint3D> points;
  points.reserve(rule1D.size() * rule1D.size() * rule1D.size());
  for (const auto& px : rule1D) {
    for (const auto& py : rule1D) {
      for (const auto& pz : rule1D) {
        points.push_back({Vec3(px.xi, py.xi, pz.xi), px.weight * py.weight * pz.weight});
      }
    }
  }
  return points;
}

// ===========================================================================
// Hex8 shape functions
// ===========================================================================

namespace hex8 {

// Natural coordinates of the 8 corner nodes, in the standard ordering used
// throughout this project (matches the common VTK_HEXAHEDRON / Abaqus C3D8
// convention: bottom face 1-2-3-4 counter-clockwise viewed from +zeta,
// top face 5-6-7-8 directly above 1-2-3-4):
//
//        8-------7
//       /|      /|        zeta
//      5-------6 |         |  eta
//      | |     | |         | /
//      | 4-----|-3         |/
//      |/      |/          o------ xi
//      1-------2
//
inline constexpr std::array<std::array<double, 3>, 8> kNaturalCoords = {{
    {-1.0, -1.0, -1.0},
    {+1.0, -1.0, -1.0},
    {+1.0, +1.0, -1.0},
    {-1.0, +1.0, -1.0},
    {-1.0, -1.0, +1.0},
    {+1.0, -1.0, +1.0},
    {+1.0, +1.0, +1.0},
    {-1.0, +1.0, +1.0},
}};

/// N_a(xi, eta, zeta) for all 8 nodes.
inline Eigen::Matrix<double, 8, 1> shapeFunctions(double xi, double eta, double zeta) {
  Eigen::Matrix<double, 8, 1> N;
  for (int a = 0; a < 8; ++a) {
    const auto& c = kNaturalCoords[a];
    N(a) = 0.125 * (1.0 + c[0] * xi) * (1.0 + c[1] * eta) * (1.0 + c[2] * zeta);
  }
  return N;
}

/// d(N_a)/d(xi, eta, zeta) for all 8 nodes: row a = grad_xi(N_a).
inline Eigen::Matrix<double, 8, 3> shapeFunctionNaturalGradients(double xi, double eta,
                                                                   double zeta) {
  Eigen::Matrix<double, 8, 3> dN;
  for (int a = 0; a < 8; ++a) {
    const auto& c = kNaturalCoords[a];
    dN(a, 0) = 0.125 * c[0] * (1.0 + c[1] * eta) * (1.0 + c[2] * zeta);
    dN(a, 1) = 0.125 * c[1] * (1.0 + c[0] * xi) * (1.0 + c[2] * zeta);
    dN(a, 2) = 0.125 * c[2] * (1.0 + c[0] * xi) * (1.0 + c[1] * eta);
  }
  return dN;
}

}  // namespace hex8

// ===========================================================================
// Isoparametric geometry (Jacobian + physical gradients) at one point
// ===========================================================================

/// Everything the Jacobian machinery produces at one (xi, eta, zeta): the
/// isoparametric Jacobian matrix, its determinant, and the resulting
/// physical/reference shape-function gradients. See the file header for
/// why this is never named "J"/"detJ" (that's reserved for kinematics.hpp's
/// continuum J = det(F)).
struct Hex8Geometry {
  Mat3 dXdXi = Mat3::Identity();              ///< (dXdXi)_ij = d(X_i)/d(xi_j)
  double detJ_element = 1.0;                   ///< det(dXdXi); NOT the continuum J = det(F)
  Eigen::Matrix<double, 8, 3> dNdX;             ///< row a = grad_X(N_a), physical/reference gradient
};

/// Computes Hex8Geometry at natural coordinates (xi, eta, zeta) for an
/// element whose 8 nodes sit at physical coordinates X (same ordering as
/// hex8::kNaturalCoords). X may be reference (undeformed) or current
/// coordinates -- this function is agnostic; Phase 2's Total-Lagrangian
/// assembler will call it once per element with REFERENCE coordinates to
/// get the (constant, since the reference configuration never changes
/// during a Newton iteration) dN/dX operator used to build F = I + du/dX.
inline Hex8Geometry computeHex8Geometry(const std::array<Vec3, 8>& X, double xi, double eta,
                                         double zeta) {
  const Eigen::Matrix<double, 8, 3> dNdXi = hex8::shapeFunctionNaturalGradients(xi, eta, zeta);

  Eigen::Matrix<double, 8, 3> Xmat;
  for (int a = 0; a < 8; ++a) Xmat.row(a) = X[a].transpose();

  Hex8Geometry g;
  g.dXdXi = Xmat.transpose() * dNdXi;  // 3x3: sum_a X_a(i) * dNdXi(a,j)
  g.detJ_element = g.dXdXi.determinant();
  if (g.detJ_element <= 0.0) {
    throw std::runtime_error(
        "computeHex8Geometry: non-positive isoparametric Jacobian determinant "
        "(inverted or degenerate element)");
  }
  g.dNdX = dNdXi * g.dXdXi.inverse();
  return g;
}

/// Element volume, computed by integrating detJ_element over the reference
/// cube with the Gauss rule: V = sum_gp weight_gp * detJ_element(gp). A
/// useful building block and, more importantly here, a direct physical
/// check on the Jacobian machinery (see tests/test_elements.cpp).
inline double hex8Volume(const std::array<Vec3, 8>& X, int pointsPerDirection = 2) {
  double V = 0.0;
  for (const GaussPoint3D& gp : hex8GaussRule(pointsPerDirection)) {
    const Hex8Geometry g = computeHex8Geometry(X, gp.xi.x(), gp.xi.y(), gp.xi.z());
    V += gp.weight * g.detJ_element;
  }
  return V;
}

}  // namespace lca::fea
