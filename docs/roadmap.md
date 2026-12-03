# Roadmap

This roadmap defines the intended scope of LCA-FEA-Lab. It is a plan, not a status report. A phase is complete only when its exit criteria in [verification.md](verification.md) pass and the whole suite is green.

## Ground rules

1. Every feature lands with a test in the same change.
2. No number is reported before `scripts/verify.sh` or a named test produces it.
3. The baseline suite stays green at every phase boundary.
4. Tolerances and synthetic parameters live in tests, not only in prose.
5. A failed target is reported with the measured value and the reason; it is not hidden by tuning.

## M0: offline baseline (done)

Repository structure, C++17 CMake build, vendored Eigen 3.4.0 and doctest 2.4.11, version target, doctest harness, and offline verification script.

Exit criterion: clean configure, build, and `ctest` pass.

## Phase 1: material point (complete)

Deliverables:

- Total-Lagrangian kinematics with `F`, `C`, `J`, `I1`, and `I4`.
- Multiplicative Flory split with decoupled volumetric and isochoric invariants.
- HGO-type fibre reinforcement with the Macaulay bracket applied to the isochoric stretch.
- Analytic second Piola-Kirchhoff stress and fourth-order material tangent.
- Central finite-difference checks on synthetic deformation gradients, including an oblique fibre.
- Explicit documentation of the C1 but not C2 reference-state tangent jump.

Exit criteria: V1 and V2.

## Phase 2: element and solver (in progress)

Delivered so far:

- Isoparametric Hex8 shape functions and local derivatives.
- Jacobian of the reference-to-parent mapping.
- Gauss points and weights for Hex8 quadrature.
- Tests for the implemented Hex8 behaviour.

Still missing:

- Tet4 element and its quadrature.
- Sparse assembly of the internal force vector `f_int` and consistent tangent matrix `K_T`.
- Incremental Newton-Raphson solver with load steps.
- Dirichlet and Neumann boundary conditions.
- Unit-cube patch test and uniaxial/simple-shear benchmarks.

Exit criteria: V3, V4, V5, and V6.

## Phase 3: synthetic ACL scenario (planned)

Deliverables:

- Procedural synthetic ACL geometry with a fixed seed.
- Deterministic collagen fibre field, insertion angles, and pretension.
- Lachman-like and anterior-drawer displacement scenarios.
- Output CSV/JSON with fixed units and data provenance.

Exit criteria: V7 and a green full suite.

## Phase 4: reporting and viewer (planned)

Deliverables:

- Static viewer served locally with the Python standard library.
- Convergence history, force-displacement curves, mesh display, and data provenance.
- Final verification report, known limitations, and clean-clone instructions.

## Risks

| Risk | Mitigation |
| --- | --- |
| Analytic tangent is wrong | Finite-difference check before assembly uses it |
| Volumetric locking | Keep the volumetric/isochoric split explicit and test near incompressibility |
| Fibre loads under pure dilatation | Use the isochoric invariant `I4_bar`, not the raw `I4` |
| Patch test fails | Freeze element formulation before adding nonlinear material complexity |
| Newton solver diverges | Use load stepping, documented stopping criteria, and convergence logs |
| Synthetic scenario is mistaken for clinical data | Keep fixed-seed procedural generation and label all outputs synthetic |
