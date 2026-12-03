# LCA-FEA-Lab

A C++17 workbench for nonlinear finite-element analysis of a synthetically
generated anterior cruciate ligament (ACL/LCA), built around a consistent
material tangent and verifiable element formulations.

The project targets total-Lagrangian soft-tissue mechanics: a decoupled
volumetric/isochoric HGO material, isoparametric Hex8 elements, sparse
assembly, and a Newton-Raphson solver with a reproducible Lachman-like loading
scenario. The scaffold contains verified kinematics, material-point
constitutive laws, the Hex8 element, and Gauss quadrature; the larger
milestones are planned, not claimed as complete. It is not a clinical tool and
it uses no patient data: geometry, collagen fibre orientation, insertion
angles, and pretension are generated procedurally with fixed seeds.

## Problem

A nonlinear soft-tissue finite-element code can produce a plausible deformation
while hiding a wrong tangent, a volumetric locking effect, or a fibre term that
loads under pure dilatation. The difficult part is not rendering a ligament
shape; it is proving that every stress and tangent is consistent, that the
element passes a patch test, and that a synthetic loading scenario is
reproducible from a fixed seed.

## Hard problem

**Build a verified nonlinear finite-element core for a synthetically generated
ACL model, with a consistent material tangent, a conservative and convergent
element formulation, and a reproducible Lachman-like or anterior-drawer loading
scenario, without using clinical data or presenting the result as a medical
tool.**

## Status

| Part | State |
| --- | --- |
| Repository scaffold, offline build, vendored Eigen/doctest, doctest suite | In place |
| Total-Lagrangian kinematics, decoupled HGO material, finite-difference tangent check | Phase 1 complete |
| Hex8 shape functions, Jacobian, Gauss quadrature | Phase 2, implemented and verified |
| Tet4, sparse assembly, Newton-Raphson, boundary conditions, patch test | Planned, not implemented |
| Synthetic ACL mesh, fibre field, Lachman-like scenario | Planned, not implemented |
| CSV/JSON output, static viewer, convergence history | Planned, not implemented |

Nothing in this repository claims that the planned phases are already done.

## Build and run

The build is offline. Eigen 3.4.0 and doctest 2.4.11 are vendored under
`external/`.

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure
```

Without Ninja, omit `-G Ninja` and use the default generator.

The full local verification pipeline is:

```bash
sh scripts/verify.sh
```

## Repository layout

```text
src/                    Current implementation headers and version source
  kinematics.hpp        Deformation gradient, right Cauchy-Green tensor, invariants
  constitutive.hpp      Strain energy, stress, material tangent, Cauchy stress
  elements.hpp          Hex8 shape functions, Jacobian, Gauss points and weights
  version.*             Small library version target
tests/                  doctest suite
docs/                   Roadmap, verification criteria, methods
scripts/                Verification pipeline
external/eigen/         Vendored Eigen 3.4.0 (MPL-2.0)
external/doctest/       Vendored doctest 2.4.11 (MIT)
data/                   Synthetic inputs only
results/                Generated outputs (not committed)
```

The paths `src/assembler.hpp`, `src/solver.hpp`, `tests/test_unit_cube.cpp`,
and `dashboard/` are design targets from the roadmap. They are not present as
files in this repository yet.

## Roadmap

| Cycle | Phase | Deliverable |
| --- | --- | --- |
| 0 | M0 | Scaffold, offline build, vendored dependencies, doctest suite |
| 1 | Phase 1 | Kinematics, decoupled HGO material model, finite-difference tangent check |
| 1 | Phase 2 | Hex8 element and Gauss quadrature verified; Tet4, assembly, Newton next |
| 2 | Phase 3 | Synthetic ACL mesh, fibre field, Lachman-like scenario |
| 3 | Phase 4 | CSV/JSON output, static viewer, convergence history, final report |

Details and exit criteria are in [`docs/roadmap.md`](docs/roadmap.md),
[`docs/verification.md`](docs/verification.md), and
[`docs/methods.md`](docs/methods.md). The numerical formulation and the
reference-state tangent note are documented in `docs/methods.md`.

## Verification policy

1. Finite differences check every analytic tangent before it is used in an
   assembly.
2. A patch test checks element completeness before a structural case is
   claimed.
3. Analytic or synthetic references come before any visual comparison.
4. Every reported number must be reproducible by a named test or
   `scripts/verify.sh`.
5. A failed target is reported with the measured value and the reason; it is
   not hidden by tuning.

## Scope and limits

- Target: offline Linux desktop, C++17, CMake, GCC or clang, 4 cores, 16 GB.
- No GPU, Docker, network, database, or system package manager required.
- Data is synthetic or analytic only. No clinical images, patient geometries,
  or real personal, medical, or financial data are used.
- No machine learning component; this is a numerical verification project.
- Units are millimetres, newtons, and MPa.
- This is not a clinical device and makes no medical claim.

## License

MIT. See [`LICENSE`](LICENSE). Third-party notices are in
[`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
