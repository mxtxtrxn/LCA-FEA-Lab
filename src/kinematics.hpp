// src/kinematics.hpp
//
// LCA-FEA-Lab -- Phase 1: material-point kinematics.
//
// Total-Lagrangian kinematics for a single material point, in terms of the
// deformation gradient F only. No elements, no shape functions, no mesh:
// F is supplied directly (by a unit test today, by an element's B-matrix in
// Phase 2). Units are mm for length, so F, C, J, I1, I4 are all
// dimensionless (F maps reference mm to current mm).
//
// Tensor definitions (indices I, J refer to the reference configuration):
//
//   Right Cauchy-Green tensor:   C = F^T F                         (symmetric, SPD for det F > 0)
//   Volume ratio:                J = det F
//   First invariant:             I1 = tr(C) = C_II
//   Fourth (fibre) invariant:    I4 = a0 . (C a0) = a0_I C_IJ a0_J
//
// a0 is a unit vector in the *reference* configuration giving the local
// collagen-fibre direction. I4 is the squared stretch along that fibre
// direction: for F = diag(lambda, ...) and a0 = e1, I4 = lambda^2.
//
// All quantities here are exact, closed-form expressions on 3x3 tensors;
// no quadrature, no assembly, nothing mesh-related lives in this file.

#pragma once

#include <Eigen/Dense>
#include <cmath>
#include <stdexcept>

namespace lca::fea {

using Mat3 = Eigen::Matrix3d;
using Vec3 = Eigen::Vector3d;

/// Right Cauchy-Green deformation tensor C = F^T F.
inline Mat3 rightCauchyGreen(const Mat3& F) {
  return F.transpose() * F;
}

/// Volume ratio J = det F. Physically J must stay > 0 (no self-penetration);
/// this function returns the signed value so callers can detect an inverted
/// element rather than silently taking abs().
inline double volumeRatio(const Mat3& F) {
  return F.determinant();
}

/// First invariant I1 = tr(C).
inline double firstInvariant(const Mat3& C) {
  return C.trace();
}

/// Fourth (fibre) invariant I4 = a0 . (C a0). a0 need not be pre-normalised;
/// callers that want the "squared fibre stretch" interpretation should pass
/// a unit vector. Throws if a0 is (numerically) the zero vector, since the
/// fibre direction is then undefined.
inline double fourthInvariant(const Mat3& C, const Vec3& a0) {
  const double normSq = a0.squaredNorm();
  if (normSq < 1e-30) {
    throw std::invalid_argument("fourthInvariant: fibre direction a0 has ~zero length");
  }
  return a0.dot(C * a0);
}

/// Bundle of the quantities every constitutive law in this project needs,
/// computed once from F (and, optionally, a fibre direction a0).
struct KinematicState {
  Mat3 F = Mat3::Identity();
  Mat3 C = Mat3::Identity();
  double J = 1.0;
  double I1 = 3.0;
  double I4 = 1.0;      ///< only meaningful if a fibre direction was supplied
  double I1_bar = 3.0;  ///< isochoric first invariant:  I1_bar = J^(-2/3) I1
  double I4_bar = 1.0;  ///< isochoric fourth invariant: I4_bar = J^(-2/3) I4 (needs a0)
};

/// J^(-2/3), the scalar that maps C -> C_bar = J^(-2/3) C (the isochoric
/// part of the multiplicative split F = J^(1/3) F_bar). Factored out since
/// both I1_bar and I4_bar need it.
inline double isochoricScale(double J) {
  return std::pow(J, -2.0 / 3.0);
}

/// Compute F, C, J, I1 (isotropic part only; no fibre direction available).
inline KinematicState computeKinematics(const Mat3& F) {
  KinematicState k;
  k.F = F;
  k.C = rightCauchyGreen(F);
  k.J = volumeRatio(F);
  k.I1 = firstInvariant(k.C);
  k.I4 = 0.0;  // undefined without a0; left at 0 as a sentinel, not used
  k.I1_bar = isochoricScale(k.J) * k.I1;
  k.I4_bar = 0.0;  // undefined without a0, same sentinel convention as I4
  return k;
}

/// Compute F, C, J, I1, I4 for a given fibre direction a0 (reference config).
inline KinematicState computeKinematics(const Mat3& F, const Vec3& a0) {
  KinematicState k = computeKinematics(F);
  k.I4 = fourthInvariant(k.C, a0);
  k.I4_bar = isochoricScale(k.J) * k.I4;
  return k;
}

/// Build a KinematicState directly from a (symmetric, SPD) C, bypassing F.
/// The strain-energy functions in constitutive.hpp only ever read
/// k.C / k.J / k.I1 / k.I4, never k.F, so this lets finite-difference tests
/// perturb C directly -- which is what Psi is actually a function of --
/// without having to invent a matching deformation gradient for every
/// perturbed C. J is reconstructed as +sqrt(det C): this is only the
/// physically correct volume ratio when C came from a valid (det F > 0)
/// configuration, which is all this project ever perturbs around; it is
/// not meant as a general replacement for computeKinematics(F).
inline KinematicState computeKinematicsFromC(const Mat3& C) {
  KinematicState k;
  k.F = Mat3::Identity();  // not meaningful here; callers must not use k.F
  k.C = C;
  const double detC = C.determinant();
  if (detC <= 0.0) {
    throw std::invalid_argument("computeKinematicsFromC: C is not SPD (det C <= 0)");
  }
  k.J = std::sqrt(detC);
  k.I1 = firstInvariant(C);
  k.I4 = 0.0;
  k.I1_bar = isochoricScale(k.J) * k.I1;
  k.I4_bar = 0.0;
  return k;
}

/// Same, with a fibre direction.
inline KinematicState computeKinematicsFromC(const Mat3& C, const Vec3& a0) {
  KinematicState k = computeKinematicsFromC(C);
  k.I4 = fourthInvariant(C, a0);
  k.I4_bar = isochoricScale(k.J) * k.I4;
  return k;
}

}  // namespace lca::fea
