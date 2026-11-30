// src/constitutive.hpp
//
// LCA-FEA-Lab -- Phase 1: material-point constitutive laws.
//
// Fully decoupled (Flory) volumetric/isochoric split. The deformation
// gradient is treated as F = J^(1/3) F_bar, where F_bar is volume
// preserving (det F_bar = 1); correspondingly C_bar = J^(-2/3) C, and the
// strain energy is
//
//   Psi(C) = Psi_vol(J) + Psi_bar(I1_bar, I4_bar)
//
//   Psi_vol(J)        = (K/2)(J-1)^2                                [near-incompressibility penalty]
//   Psi_bar(I1_bar)   = (mu/2)(I1_bar - 3)                          [isochoric matrix term]
//   Psi_fibre(I4_bar) = (k1/(2 k2)) [exp(k2 <I4_bar-1>^2) - 1]      [HGO-style fibre term]
//
// I1_bar = J^(-2/3) I1 and I4_bar = J^(-2/3) I4 are the isochoric
// invariants (see src/kinematics.hpp). The Macaulay bracket <I4_bar-1> is
// evaluated on the ISOCHORIC fibre stretch, matching standard HGO/GOH
// practice: fibres carry load once their volume-preserving stretch exceeds
// 1, not their raw (volumetrically contaminated) stretch.
//
// NeoHookean (isotropic baseline) = Psi_vol + Psi_bar, no fibre term.
// HGO-style (anisotropic)         = Psi_vol + Psi_bar + Psi_fibre.
//
// -----------------------------------------------------------------------
// Stress and tangent derivation
//
// S = 2 dPsi/dC,  Ctan = 4 d^2Psi/dCdC = 2 dS/dC, split as S = S_vol + S_iso
// (and likewise for Ctan). S_vol/Ctan_vol are UNCHANGED from a direct-J
// formulation (Psi_vol only ever depended on J, never on the split):
//
//   p = dPsi_vol/dJ = K(J-1), p' = K
//   S_vol    = J p Cinv
//   Ctan_vol = J(p + J p')(Cinv (x) Cinv) - 2 J p (Cinv (o) Cinv)
//
// where (X (x) Y)_IJKL = X_IJ Y_KL  (dyadic) and
//       (X (o) Y)_IJKL = 1/2(X_IK Y_JL + X_IL Y_JK)  (symmetrised product).
//
// The isochoric part needs a push-forward through C_bar(C) = J^(-2/3) C.
// Define the "fictitious" (bar-space) stress and tangent using the SAME
// simple rules as a direct formulation, just evaluated on I1_bar/I4_bar:
//
//   S_bar  = 2 dPsi_bar/dC_bar = mu*I + 2 Psi_fibre'(I4_bar) * A,  A = a0 (x) a0
//   Ctan_bar = 4 d^2Psi_bar/dC_bar^2 = 4 Psi_fibre''(I4_bar) * (A (x) A)
//
// (I1_bar is linear in C_bar, same as I1 was in Phase 1, so it still
// contributes 0 curvature; only the fibre term curves.) The chain rule
// through dC_bar/dC = J^(-2/3)[I_sym - (1/3) C (x) Cinv] (I_sym = the
// symmetric 4th-order identity) gives the standard decoupled-split result
// (matches Holzapfel / Bonet & Wood, re-derived and cross-checked two
// independent ways for this project rather than copied from one source):
//
//   S_iso = J^(-2/3) DEV[S_bar],   DEV[X] = X - (1/3)(X:C) Cinv
//
//   Ctan_iso = J^(-4/3) [ Ctan_bar - (1/3)(T (x) Cinv + Cinv (x) T) + (1/9) tau (Cinv (x) Cinv) ]
//              - (2/3) [ Cinv (x) S_iso + S_iso (x) Cinv ]
//              + (2/3) q J^(-2/3) Ptilde
//
//   T     = Ctan_bar : C            (2nd order; double-contract over the LAST pair)
//   tau   = C : T  = C : Ctan_bar : C   (scalar)
//   q     = S_bar : C                   (scalar)
//   Ptilde = Cinv (o) Cinv - (1/3) Cinv (x) Cinv
//
// Written generally in terms of Ctan_bar/S_bar/T/tau/q rather than
// hard-coded for a single fibre family's (A (x) A) shape, so it stays
// correct unchanged if a second fibre family is ever added in a later
// phase (Ctan_bar would just pick up another term before the push-forward).
//
// Everything below is this derivation transcribed directly into code, with
// no hidden library calls for the differentiation itself -- only Eigen's
// matrix inverse/determinant are used as linear-algebra primitives.

#pragma once

#include "kinematics.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>

namespace lca::fea {

/// Minimal dense 4th-order tensor on R^3, stored as a flat 3x3x3x3 array.
/// Deliberately simple (not Voigt-packed) so every component can be
/// compared directly against a finite-difference estimate without any
/// basis-convention bugs.
struct Tensor4 {
  double v[3][3][3][3] = {};

  double& operator()(int i, int j, int k, int l) { return v[i][j][k][l]; }
  double operator()(int i, int j, int k, int l) const { return v[i][j][k][l]; }

  Tensor4& operator+=(const Tensor4& other) {
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
          for (int l = 0; l < 3; ++l) v[i][j][k][l] += other(i, j, k, l);
    return *this;
  }
};

/// (X (x) Y)_IJKL = X_IJ Y_KL  -- plain dyadic (outer) product of two 2nd
/// order tensors into a 4th order tensor.
inline Tensor4 dyadic(const Mat3& X, const Mat3& Y) {
  Tensor4 T;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k)
        for (int l = 0; l < 3; ++l) T(i, j, k, l) = X(i, j) * Y(k, l);
  return T;
}

/// (X (o) Y)_IJKL = 1/2 (X_IK Y_JL + X_IL Y_JK) -- the symmetrised product
/// that appears in d(C^-1)/dC and, more generally, whenever a 4th order
/// tensor must respect the minor symmetries of a tensor acting on
/// symmetric 2nd order tensors.
inline Tensor4 symmetricProduct(const Mat3& X, const Mat3& Y) {
  Tensor4 T;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k)
        for (int l = 0; l < 3; ++l)
          T(i, j, k, l) = 0.5 * (X(i, k) * Y(j, l) + X(i, l) * Y(j, k));
  return T;
}

/// Double contraction (T : dC)_IJ = T_IJKL dC_KL. Used both by the tests
/// (to turn a tangent tensor into a predicted dS for a given dC) and, in a
/// later phase, by element-level stiffness assembly.
inline Mat3 doubleContract(const Tensor4& T, const Mat3& dC) {
  Mat3 R = Mat3::Zero();
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double sum = 0.0;
      for (int k = 0; k < 3; ++k)
        for (int l = 0; l < 3; ++l) sum += T(i, j, k, l) * dC(k, l);
      R(i, j) = sum;
    }
  return R;
}

/// Everything a Newton solver (Phase 2) will eventually need from a
/// material law evaluated at one point: the energy (for diagnostics/energy
/// balance checks), the stress, and the tangent.
struct MaterialResponse {
  double psi = 0.0;
  Mat3 S = Mat3::Zero();
  Tensor4 C = Tensor4{};
};

/// Volumetric penalty, shared by every material model in this file.
/// Psi_vol(J) = (K/2)(J-1)^2, enforcing near-incompressibility for large K.
struct VolumetricPenalty {
  double K = 0.0;  ///< bulk-like penalty modulus [MPa]

  double psi(double J) const { return 0.5 * K * (J - 1.0) * (J - 1.0); }
  double p(double J) const { return K * (J - 1.0); }        // dPsi_vol/dJ
  double dp_dJ(double /*J*/) const { return K; }             // d^2Psi_vol/dJ^2 (constant)
};

inline void addVolumetricContribution(const VolumetricPenalty& vol, const KinematicState& k,
                                       MaterialResponse& out) {
  const Mat3 Cinv = k.C.inverse();
  const double J = k.J;
  const double p = vol.p(J);
  const double pPrime = vol.dp_dJ(J);

  out.psi += vol.psi(J);
  out.S += J * p * Cinv;

  Tensor4 Cvol = dyadic(Cinv, Cinv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k2 = 0; k2 < 3; ++k2)
        for (int l = 0; l < 3; ++l) Cvol(i, j, k2, l) *= J * (p + J * pPrime);

  Tensor4 Csym = symmetricProduct(Cinv, Cinv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k2 = 0; k2 < 3; ++k2)
        for (int l = 0; l < 3; ++l) Csym(i, j, k2, l) *= 2.0 * J * p;

  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k2 = 0; k2 < 3; ++k2)
        for (int l = 0; l < 3; ++l) out.C(i, j, k2, l) += Cvol(i, j, k2, l) - Csym(i, j, k2, l);
}

/// Isotropic neo-Hookean part, Psi_iso = (mu/2)(I1 - 3). Linear in I1, so it
/// contributes a constant stress and exactly zero to the tangent.
/// Isochoric matrix term Psi_bar(I1_bar) = (mu/2)(I1_bar - 3). Linear in
/// I1_bar, exactly as the Phase 1 neo-Hookean term was linear in I1: this
/// produces a "fictitious" S_bar contribution of mu*I and zero curvature,
/// BEFORE the push-forward to real stress/tangent below. (After the
/// push-forward this term generally does end up with a nonzero tangent --
/// that is an effect of the push, not of this struct.)
struct NeoHookeanIsochoric {
  double mu = 0.0;  ///< shear-like modulus [MPa]

  double psi(double I1_bar) const { return 0.5 * mu * (I1_bar - 3.0); }
};

/// Adds this term's contribution to the FICTITIOUS (bar-space) response:
/// psi/S_bar/Ctan_bar evaluated as if C_bar were the independent variable,
/// using I1_bar in place of I1. Must be pushed forward via
/// pushIsochoricContribution() before it represents real stress/tangent.
inline void addNeoHookeanContribution(const NeoHookeanIsochoric& nh, const KinematicState& k,
                                       MaterialResponse& outBar) {
  outBar.psi += nh.psi(k.I1_bar);
  outBar.S += nh.mu * Mat3::Identity();
  // d^2Psi_bar/dC_bar^2 = 0 for this term: nothing added to outBar.C.
}

/// HGO-style exponential fibre term, active only when I4_bar > 1 (fibres
/// carry tension only, evaluated on the ISOCHORIC fibre stretch -- see the
/// file header comment for why I4_bar rather than raw I4). a0 must be a
/// unit vector; A = a0 (x) a0.
struct ExponentialFibreFamily {
  double k1 = 0.0;  ///< fibre modulus-like parameter [MPa]
  double k2 = 0.0;  ///< dimensionless exponential stiffening parameter
  Vec3 a0 = Vec3::UnitX();

  double macaulay(double I4_bar) const { return std::max(I4_bar - 1.0, 0.0); }

  double psi(double I4_bar) const {
    const double E = macaulay(I4_bar);
    if (E <= 0.0) return 0.0;
    return (k1 / (2.0 * k2)) * (std::exp(k2 * E * E) - 1.0);
  }
  double dPsi_dI4(double I4_bar) const {
    const double E = macaulay(I4_bar);
    if (E <= 0.0) return 0.0;
    return k1 * E * std::exp(k2 * E * E);
  }
  double d2Psi_dI4dI4(double I4_bar) const {
    const double E = macaulay(I4_bar);
    if (E <= 0.0) return 0.0;
    return k1 * std::exp(k2 * E * E) * (1.0 + 2.0 * k2 * E * E);
  }
};

/// Adds this term's contribution to the FICTITIOUS (bar-space) response,
/// using k.I4_bar (not k.I4) as the Macaulay-bracket argument.
inline void addFibreContribution(const ExponentialFibreFamily& fib, const KinematicState& k,
                                  MaterialResponse& outBar) {
  const Mat3 A = fib.a0 * fib.a0.transpose();
  outBar.psi += fib.psi(k.I4_bar);
  outBar.S += 2.0 * fib.dPsi_dI4(k.I4_bar) * A;

  const double curvature = 4.0 * fib.d2Psi_dI4dI4(k.I4_bar);
  if (curvature != 0.0) {
    Tensor4 AA = dyadic(A, A);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        for (int k2 = 0; k2 < 3; ++k2)
          for (int l = 0; l < 3; ++l) outBar.C(i, j, k2, l) += curvature * AA(i, j, k2, l);
  }
}

/// DEV[X] = X - (1/3)(X:C) Cinv -- the Lagrangian deviatoric operator that
/// projects a 2nd-order tensor onto the subspace tangent to {C : det = const}.
/// X:C is the full double contraction sum_IJ X_IJ C_IJ (both symmetric, so
/// this is just the elementwise product summed).
inline Mat3 lagrangianDeviator(const Mat3& X, const Mat3& C, const Mat3& Cinv) {
  const double XcolonC = (X.array() * C.array()).sum();
  return X - (XcolonC / 3.0) * Cinv;
}

/// Pushes a FICTITIOUS (bar-space) response forward through
/// C_bar(C) = J^(-2/3) C and ADDS the result into the real response `out`
/// (S_iso, Ctan_iso -- see the file header comment for the full
/// derivation). The energy itself needs no projection (it's already the
/// correct scalar contribution). `outBar` must already hold S_bar/Ctan_bar
/// from one or more add*Contribution(..., outBar) calls.
inline void pushIsochoricContribution(const MaterialResponse& outBar, const KinematicState& k,
                                       MaterialResponse& out) {
  const Mat3& C = k.C;
  const Mat3 Cinv = C.inverse();
  const double Jm23 = isochoricScale(k.J);  // J^(-2/3)
  const double Jm43 = Jm23 * Jm23;          // J^(-4/3)

  out.psi += outBar.psi;

  const Mat3 Siso = Jm23 * lagrangianDeviator(outBar.S, C, Cinv);
  out.S += Siso;

  const Mat3 T = doubleContract(outBar.C, C);            // T = Ctan_bar : C
  const double tau = (C.array() * T.array()).sum();      // tau = C : T
  const double q = (outBar.S.array() * C.array()).sum(); // q = S_bar : C

  Tensor4 term1 = outBar.C;
  Tensor4 TCinv = dyadic(T, Cinv);
  Tensor4 CinvT = dyadic(Cinv, T);
  Tensor4 CinvCinv = dyadic(Cinv, Cinv);
  Tensor4 Ptilde = symmetricProduct(Cinv, Cinv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k2 = 0; k2 < 3; ++k2)
        for (int l = 0; l < 3; ++l) {
          Ptilde(i, j, k2, l) -= (1.0 / 3.0) * CinvCinv(i, j, k2, l);
          term1(i, j, k2, l) +=
              -(1.0 / 3.0) * (TCinv(i, j, k2, l) + CinvT(i, j, k2, l)) + (tau / 9.0) * CinvCinv(i, j, k2, l);
        }

  Tensor4 CinvSiso = dyadic(Cinv, Siso);
  Tensor4 SisoCinv = dyadic(Siso, Cinv);

  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k2 = 0; k2 < 3; ++k2)
        for (int l = 0; l < 3; ++l) {
          out.C(i, j, k2, l) += Jm43 * term1(i, j, k2, l) -
                                 (2.0 / 3.0) * (CinvSiso(i, j, k2, l) + SisoCinv(i, j, k2, l)) +
                                 (2.0 / 3.0) * q * Jm23 * Ptilde(i, j, k2, l);
        }
}

/// Parameters for the isotropic baseline material.
struct NeoHookeanParams {
  double mu = 1.0;    ///< MPa
  double K = 100.0;   ///< MPa, volumetric penalty
};

/// Parameters for the anisotropic HGO-style material (single fibre family).
struct HGOParams {
  double mu = 1.0;    ///< MPa, matrix shear-like modulus
  double K = 100.0;   ///< MPa, volumetric penalty
  double k1 = 1.0;    ///< MPa, fibre modulus-like parameter
  double k2 = 1.0;    ///< dimensionless
  Vec3 a0 = Vec3::UnitX();
};

/// Core evaluation shared by every entry point below: Psi, S and the
/// tangent are genuinely functions of C (and, for HGO, a0), which is why
/// this takes a KinematicState rather than F directly. Volumetric part
/// goes straight into `out` (it never involved the split); the isochoric
/// part is built up in a separate fictitious response `outBar` and then
/// pushed forward into `out`.
inline MaterialResponse neoHookeanResponseFromState(const KinematicState& k,
                                                      const NeoHookeanParams& params) {
  MaterialResponse out;
  addVolumetricContribution(VolumetricPenalty{params.K}, k, out);

  MaterialResponse outBar;
  addNeoHookeanContribution(NeoHookeanIsochoric{params.mu}, k, outBar);
  pushIsochoricContribution(outBar, k, out);
  return out;
}

inline MaterialResponse hgoResponseFromState(const KinematicState& k, const HGOParams& params) {
  MaterialResponse out;
  addVolumetricContribution(VolumetricPenalty{params.K}, k, out);

  MaterialResponse outBar;
  addNeoHookeanContribution(NeoHookeanIsochoric{params.mu}, k, outBar);
  addFibreContribution(ExponentialFibreFamily{params.k1, params.k2, params.a0}, k, outBar);
  pushIsochoricContribution(outBar, k, out);
  return out;
}

/// Evaluate the isotropic neo-Hookean baseline at deformation gradient F.
inline MaterialResponse neoHookeanResponse(const Mat3& F, const NeoHookeanParams& params) {
  return neoHookeanResponseFromState(computeKinematics(F), params);
}

/// Evaluate the anisotropic HGO-style material (matrix + single fibre
/// family) at deformation gradient F.
inline MaterialResponse hgoResponse(const Mat3& F, const HGOParams& params) {
  return hgoResponseFromState(computeKinematics(F, params.a0), params);
}

/// Same evaluations, but starting directly from C instead of F. Intended
/// for finite-difference verification of S and the tangent, since Psi is
/// defined in terms of C: perturbing C directly (and reconstructing J via
/// computeKinematicsFromC) avoids having to invent an F for every
/// perturbed C.
inline MaterialResponse neoHookeanResponseFromC(const Mat3& C, const NeoHookeanParams& params) {
  return neoHookeanResponseFromState(computeKinematicsFromC(C), params);
}

inline MaterialResponse hgoResponseFromC(const Mat3& C, const HGOParams& params) {
  return hgoResponseFromState(computeKinematicsFromC(C, params.a0), params);
}

/// Push-forward of the 2nd Piola-Kirchhoff stress S to Cauchy (true) stress:
///   sigma = (1/J) F S F^T
/// This is the standard Total-Lagrangian -> current-configuration stress
/// transformation; J here must be computed from the *same* F used for S.
inline Mat3 cauchyStress(const Mat3& F, const Mat3& S) {
  const double J = F.determinant();
  return (F * S * F.transpose()) / J;
}

}  // namespace lca::fea
