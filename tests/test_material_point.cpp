// tests/test_material_point.cpp
//
// Physical verification of src/constitutive.hpp:
//   1. Analytical tangent C validated against central finite differences
//      of the analytical stress S, over several synthetic deformation
//      states and both material models.
//   2. Volumetric-penalty behaviour: the penalty stress scales linearly
//      with K and vanishes exactly at isochoric (J = 1) states.
//   3. S -> Cauchy stress push-forward sanity check.
//   4. The classical closed-form incompressible neo-Hookean uniaxial
//      curve, sigma11 = mu*(lambda^2 - 1/lambda), approached in the limit
//      of a stiff volumetric penalty, via a small material-point-only
//      root find for the (traction-free) lateral stretch. This is test
//      support code only -- a 1D secant iteration on a single point -- and
//      is not the project's FE Newton-Raphson solver, which stays out of
//      scope until Phase 2.

#include "doctest.h"
#include "constitutive.hpp"

#include <cmath>
#include <vector>

using namespace lca::fea;

namespace {

constexpr double kFDTol = 2e-5;  // relative/absolute tolerance for FD-vs-analytical tangent

/// One of the 6 canonical basis directions for symmetric 3x3 perturbations:
/// diagonal (a==b) gives E_aa; off-diagonal gives E_ab + E_ba, matching the
/// physical constraint that any admissible variation of C must stay
/// symmetric.
Mat3 symmetricBasis(int a, int b) {
  Mat3 E = Mat3::Zero();
  if (a == b) {
    E(a, a) = 1.0;
  } else {
    E(a, b) = 1.0;
    E(b, a) = 1.0;
  }
  return E;
}

/// Checks dS/dC (central difference on the *analytical* S) against
/// 0.5 * (Ctan : dC) for every one of the 6 symmetric basis directions.
/// The factor 0.5 comes from Ctan = 2 dS/dC summing over BOTH C_ab and
/// C_ba for an off-diagonal direction (see src/constitutive.hpp header
/// comment); verifying it this way, numerically, is the actual proof that
/// the bookkeeping is right, independent of the derivation on paper.
template <typename ResponseFromCFn>
void checkTangentAgainstFiniteDifferences(const Mat3& C0, ResponseFromCFn responseFromC,
                                           double eps = 1e-6) {
  const MaterialResponse base = responseFromC(C0);

  for (int a = 0; a < 3; ++a) {
    for (int b = a; b < 3; ++b) {
      const Mat3 dC = symmetricBasis(a, b);

      const Mat3 Cp = C0 + eps * dC;
      const Mat3 Cm = C0 - eps * dC;
      const MaterialResponse respPlus = responseFromC(Cp);
      const MaterialResponse respMinus = responseFromC(Cm);

      const Mat3 numericDS = (respPlus.S - respMinus.S) / (2.0 * eps);
      const Mat3 analyticDS = 0.5 * doubleContract(base.C, dC);

      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          const double diff = std::abs(numericDS(i, j) - analyticDS(i, j));
          const double scale = std::max(1.0, std::abs(analyticDS(i, j)));
          INFO("direction (", a, ",", b, ") component (", i, ",", j, ")");
          CHECK(diff <= kFDTol * scale);
        }
      }
    }
  }
}

/// A handful of distinct deformation gradients: identity, uniaxial,
/// biaxial, simple shear, and a general stretch+shear combination. Not
/// random -- fixed and inspectable, as required for a from-scratch
/// verification suite. Fine for kinematics and for the (fibre-free)
/// neo-Hookean tangent check; NOT used for the HGO tangent check below
/// (see fibreSafeDeformationGradients for why).
std::vector<Mat3> syntheticDeformationGradients() {
  std::vector<Mat3> Fs;

  Fs.push_back(Mat3::Identity());

  Mat3 uniaxial = Mat3::Identity();
  uniaxial(0, 0) = 1.25;
  Fs.push_back(uniaxial);

  Mat3 biaxial = Mat3::Identity();
  biaxial(0, 0) = 1.3;
  biaxial(1, 1) = 0.9;
  biaxial(2, 2) = 1.05;
  Fs.push_back(biaxial);

  Mat3 shear = Mat3::Identity();
  shear(0, 1) = 0.35;
  Fs.push_back(shear);

  Mat3 combo;
  combo << 1.20, 0.30, 0.00, 0.00, 0.95, 0.10, 0.00, 0.00, 1.05;
  Fs.push_back(combo);

  return Fs;
}

/// A pure stretch of factor lambda along direction a0 (assumed unit),
/// leaving directions orthogonal to a0 unchanged: F = I + (lambda-1) a0a0^T.
/// Gives the clean, exact relation I4 = lambda^2 and J = lambda (verified
/// below), which makes it easy to land deliberately on either side of the
/// fibre's slack/taut threshold -- now I4_bar = 1, since the Macaulay
/// bracket is evaluated on the isochoric invariant.
Mat3 stretchAlongDirection(const Vec3& a0, double lambda) {
  const Mat3 A = a0 * a0.transpose();
  return Mat3::Identity() + (lambda - 1.0) * A;
}

/// Deformation states for the HGO tangent FD check, chosen so that I4_bar
/// (the Macaulay-bracket argument, now that fibres switch on the isochoric
/// stretch) stays clearly away from the engagement threshold I4_bar = 1
/// under a +-eps perturbation of C. The HGO energy's Macaulay bracket
/// <I4_bar-1> makes Psi_fibre only C^1 (not C^2) AT I4_bar = 1 itself: the
/// reference (undeformed) state has I4_bar = 1 for *any* fibre direction by
/// definition (J = 1 and I4 = 1 there, so I4_bar = J^(-2/3) I4 = 1 too), so
/// a central-difference estimate of the *tangent* straddling that point is
/// not expected to converge -- that is a property of the model, verified
/// separately below, not a defect in the analytical tangent. Away from the
/// kink the energy is smooth and the tangent check applies normally.
/// (For a pure stretch along a0, J = lambda, so I4_bar = lambda^(4/3) --
/// still clearly off 1 for the lambda values below.)
std::vector<Mat3> fibreSafeDeformationGradients(const Vec3& a0) {
  std::vector<Mat3> Fs;
  Fs.push_back(stretchAlongDirection(a0, 1.2));  // fibre clearly taut,  I4_bar = 1.2^(4/3) = 1.274
  Fs.push_back(stretchAlongDirection(a0, 0.8));  // fibre clearly slack, I4_bar = 0.8^(4/3) = 0.748
  Fs.push_back(stretchAlongDirection(a0, 1.6));  // strongly taut,       I4_bar = 1.6^(4/3) = 1.953

  Mat3 biaxial = Mat3::Identity();
  biaxial(0, 0) = 1.3;
  biaxial(1, 1) = 0.9;
  biaxial(2, 2) = 1.05;
  Fs.push_back(biaxial);

  Mat3 combo;
  combo << 1.20, 0.30, 0.00, 0.00, 0.95, 0.10, 0.00, 0.00, 1.05;
  Fs.push_back(combo);

  return Fs;
}

}  // namespace

TEST_CASE("neo-Hookean tangent matches finite differences on several deformation states") {
  const NeoHookeanParams params{/*mu=*/5.0, /*K=*/500.0};
  for (const Mat3& F : syntheticDeformationGradients()) {
    const Mat3 C0 = rightCauchyGreen(F);
    checkTangentAgainstFiniteDifferences(
        C0, [&](const Mat3& C) { return neoHookeanResponseFromC(C, params); });
  }
}

TEST_CASE("HGO tangent matches finite differences on several deformation states (axis-aligned fibre)") {
  HGOParams params;
  params.mu = 2.0;
  params.K = 500.0;
  params.k1 = 3.0;
  params.k2 = 2.0;
  params.a0 = Vec3::UnitX();

  for (const Mat3& F : fibreSafeDeformationGradients(params.a0)) {
    const Mat3 C0 = rightCauchyGreen(F);
    const KinematicState k0 = computeKinematicsFromC(C0, params.a0);
    REQUIRE_MESSAGE(std::abs(k0.I4_bar - 1.0) > 0.05,
                     "test state must stay clear of the I4_bar=1 fibre-engagement kink");
    checkTangentAgainstFiniteDifferences(
        C0, [&](const Mat3& C) { return hgoResponseFromC(C, params); });
  }
}

TEST_CASE("HGO tangent matches finite differences for an oblique fibre direction") {
  HGOParams params;
  params.mu = 2.0;
  params.K = 500.0;
  params.k1 = 4.0;
  params.k2 = 1.5;
  params.a0 = Vec3(0.8, 0.6, 0.0);  // already unit length: 0.8^2 + 0.6^2 = 1

  for (const Mat3& F : fibreSafeDeformationGradients(params.a0)) {
    const Mat3 C0 = rightCauchyGreen(F);
    const KinematicState k0 = computeKinematicsFromC(C0, params.a0);
    REQUIRE_MESSAGE(std::abs(k0.I4_bar - 1.0) > 0.05,
                     "test state must stay clear of the I4_bar=1 fibre-engagement kink");
    checkTangentAgainstFiniteDifferences(
        C0, [&](const Mat3& C) { return hgoResponseFromC(C, params); });
  }
}

TEST_CASE("HGO fibre term alone: S is continuous at I4_bar = 1, but the tangent has a bounded "
          "jump (expected Macaulay-bracket kink, not a defect)") {
  // Isolate the fibre contribution via addFibreContribution() directly, so
  // this test is not confounded by the volumetric term's own (tiny but
  // nonzero) sensitivity to the small change in J that any stretch probe
  // introduces -- we want to know about the fibre term specifically.
  const ExponentialFibreFamily fib{/*k1=*/3.0, /*k2=*/2.0, Vec3::UnitX()};

  auto fibreOnlyResponse = [&](double I4_bar) {
    KinematicState k;
    k.C = Mat3::Identity();  // unused by addFibreContribution beyond bookkeeping
    k.I4_bar = I4_bar;       // addFibreContribution reads I4_bar (isochoric), not raw I4
    MaterialResponse out;
    addFibreContribution(fib, k, out);
    return out;
  };

  const double delta = 1e-7;
  const MaterialResponse rBelow = fibreOnlyResponse(1.0 - delta);  // fibre slack, E = 0
  const MaterialResponse rAt = fibreOnlyResponse(1.0);             // exactly at the threshold
  const MaterialResponse rAbove = fibreOnlyResponse(1.0 + delta);  // fibre just taut

  // Stress (first derivative of Psi_fibre) is continuous: no force jump
  // when a fibre crosses from slack to taut -- both sides agree with the
  // "at" state to within the probe's own O(delta) size.
  // (rAt.S is exactly zero, so these use an absolute norm rather than
  // Eigen's isApprox -- a relative comparison against an exact zero is
  // vacuous.)
  CHECK(rBelow.S.norm() < 1e-9);
  CHECK(rAbove.S.norm() < 1e-5);  // O(k1 * delta) = O(3e-7), well under this bound
  CHECK(rAt.S.isZero(1e-12));     // dPsi_fibre/dI4 = k1*E = 0 exactly at E = 0

  // Tangent (second derivative) is, by construction, exactly 0 on the
  // slack side (E = 0 identically there) and rises to
  // 4*k1*(A (x) A)_(0,0,0,0) = 4*k1 on the taut side as E -> 0+: a genuine,
  // bounded jump of size 4*k1, not a numerical artefact and not something
  // the finite-difference tangent check above is expected to reproduce
  // when straddling this exact point.
  CHECK(rBelow.C(0, 0, 0, 0) == doctest::Approx(0.0).epsilon(1e-9));
  CHECK(rAbove.C(0, 0, 0, 0) == doctest::Approx(4.0 * fib.k1).epsilon(1e-3));
}

TEST_CASE("volumetric penalty: stress scales linearly with K and vanishes exactly at J = 1") {
  // S_vol = J * K * (J-1) * Cinv is additive and independent of the
  // isochoric part, so the *difference* from the K-independent isochoric
  // contribution must scale linearly with K for fixed C. We isolate that
  // isochoric-only baseline by evaluating with K=0 (which makes
  // addVolumetricContribution contribute exactly zero, p = K(J-1) = 0): this
  // is NOT the same as mu*I any more, since the isochoric part now goes
  // through the push-forward (S_iso = J^(-2/3) DEV[mu*I]) rather than
  // landing in S unmodified.
  const double lambda = 1.05;  // J = lambda^3 != 1
  Mat3 F = lambda * Mat3::Identity();

  NeoHookeanParams p1{/*mu=*/3.0, /*K=*/100.0};
  NeoHookeanParams p2{/*mu=*/3.0, /*K=*/400.0};  // 4x stiffer penalty, same mu
  NeoHookeanParams p0{/*mu=*/3.0, /*K=*/0.0};    // isochoric-only baseline

  const MaterialResponse r1 = neoHookeanResponse(F, p1);
  const MaterialResponse r2 = neoHookeanResponse(F, p2);
  const MaterialResponse r0 = neoHookeanResponse(F, p0);

  const Mat3 volContribution1 = r1.S - r0.S;
  const Mat3 volContribution2 = r2.S - r0.S;

  // volContribution2 should be (K2/K1) = 4x volContribution1, componentwise.
  REQUIRE(volContribution1.norm() > 1e-8);
  const double ratio = volContribution2.norm() / volContribution1.norm();
  CHECK(ratio == doctest::Approx(p2.K / p1.K).epsilon(1e-9));

  // At an exactly isochoric state (simple shear, J = 1 for any gamma), the
  // volumetric stress contribution must vanish regardless of how large K
  // is -- the penalty should never "fight" a volume-preserving motion.
  Mat3 Fshear = Mat3::Identity();
  Fshear(0, 1) = 0.6;
  REQUIRE(Fshear.determinant() == doctest::Approx(1.0).epsilon(1e-12));

  NeoHookeanParams pHuge{/*mu=*/3.0, /*K=*/1.0e7};
  const MaterialResponse rShear = neoHookeanResponse(Fshear, pHuge);
  const MaterialResponse rShearIsochoricOnly = neoHookeanResponse(Fshear, NeoHookeanParams{3.0, 0.0});
  const Mat3 volAtJ1 = rShear.S - rShearIsochoricOnly.S;
  CHECK(volAtJ1.norm() < 1e-6);  // ~0 even though K is enormous
}

TEST_CASE("Cauchy stress push-forward: sigma = F S F^T / J") {
  const NeoHookeanParams params{/*mu=*/4.0, /*K=*/300.0};
  Mat3 F = Mat3::Identity();
  F(0, 0) = 1.4;

  const MaterialResponse resp = neoHookeanResponse(F, params);
  const Mat3 sigma = cauchyStress(F, resp.S);

  CHECK(sigma.isApprox(sigma.transpose(), 1e-12));  // Cauchy stress must be symmetric

  const double J = F.determinant();
  CHECK(sigma(0, 0) == doctest::Approx(F(0, 0) * F(0, 0) * resp.S(0, 0) / J).epsilon(1e-10));
  CHECK(sigma(1, 1) == doctest::Approx(resp.S(1, 1) / J).epsilon(1e-10));  // F(1,1) = 1
  CHECK(sigma(0, 1) == doctest::Approx(0.0).epsilon(1e-10));               // no shear here
}

namespace {

/// Test-only scalar root find (secant method): for a prescribed axial
/// stretch lambda1 and an isotropic material, find the lateral stretch
/// lambda_t (equal in both transverse directions by symmetry) that makes
/// the lateral Cauchy stress vanish -- i.e. the classic "free lateral
/// surfaces" uniaxial tension boundary condition, evaluated at a single
/// material point. Not the project's FE solver: no mesh, no global
/// system, just one scalar equation at one point.
double solveLateralStretchForFreeUniaxial(double lambda1, const NeoHookeanParams& params) {
  auto lateralCauchyStress = [&](double lambdaT) {
    Mat3 F = Mat3::Identity();
    F(0, 0) = lambda1;
    F(1, 1) = lambdaT;
    F(2, 2) = lambdaT;
    const MaterialResponse resp = neoHookeanResponse(F, params);
    return cauchyStress(F, resp.S)(1, 1);
  };

  double x0 = 1.0 / std::sqrt(lambda1);  // ideal-incompressible guess
  double x1 = x0 * 1.01;
  double f0 = lateralCauchyStress(x0);
  double f1 = lateralCauchyStress(x1);

  for (int iter = 0; iter < 80 && std::abs(f1) > 1e-12; ++iter) {
    const double denom = (f1 - f0);
    if (std::abs(denom) < 1e-15) break;
    const double x2 = x1 - f1 * (x1 - x0) / denom;
    x0 = x1;
    f0 = f1;
    x1 = x2;
    f1 = lateralCauchyStress(x1);
  }
  return x1;
}

}  // namespace

TEST_CASE("uniaxial tension (free lateral surfaces) converges to the incompressible "
          "neo-Hookean curve sigma11 = mu(lambda^2 - 1/lambda) as K grows") {
  const double mu = 1.0;
  const NeoHookeanParams loose{mu, /*K=*/200.0};
  const NeoHookeanParams stiff{mu, /*K=*/20000.0};

  for (double lambda1 : {1.1, 1.3, 1.5}) {
    const double ltLoose = solveLateralStretchForFreeUniaxial(lambda1, loose);
    const double ltStiff = solveLateralStretchForFreeUniaxial(lambda1, stiff);

    Mat3 Floose = Mat3::Identity();
    Floose(0, 0) = lambda1;
    Floose(1, 1) = ltLoose;
    Floose(2, 2) = ltLoose;

    Mat3 Fstiff = Mat3::Identity();
    Fstiff(0, 0) = lambda1;
    Fstiff(1, 1) = ltStiff;
    Fstiff(2, 2) = ltStiff;

    const double sigma11Loose = cauchyStress(Floose, neoHookeanResponse(Floose, loose).S)(0, 0);
    const double sigma11Stiff = cauchyStress(Fstiff, neoHookeanResponse(Fstiff, stiff).S)(0, 0);

    const double sigma11Exact = mu * (lambda1 * lambda1 - 1.0 / lambda1);

    const double errLoose = std::abs(sigma11Loose - sigma11Exact) / sigma11Exact;
    const double errStiff = std::abs(sigma11Stiff - sigma11Exact) / sigma11Exact;

    INFO("lambda1 = ", lambda1, ", errLoose = ", errLoose, ", errStiff = ", errStiff);
    CHECK(errStiff < errLoose);  // stiffer penalty tracks the incompressible curve more closely
    CHECK(errStiff < 2e-3);      // and is already within ~0.2% of the closed-form curve

    // The traction-free lateral stretch should also drive J close to 1
    // for the stiff case, consistent with "near-incompressible".
    const double Jstiff = lambda1 * ltStiff * ltStiff;
    CHECK(Jstiff == doctest::Approx(1.0).epsilon(2e-3));
  }
}
