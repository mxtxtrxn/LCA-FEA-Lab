# LCA-FEA-Lab

A from-scratch C++17 nonlinear finite-element workbench for synthetic biomechanical simulation of the anterior cruciate ligament (LCA or ACL). It is not a clinical tool and it uses no patient data. Geometry, collagen fibre orientation, insertion angles, and pretension are generated procedurally with fixed seeds.

**Repository:** https://github.com/mxtxtrxn/LCA-FEA-Lab

Current status: **Phase 1 is complete** (total-Lagrangian kinematics and material-point constitutive laws). **Phase 2 is in progress**: the isoparametric Hex8 element (shape functions, Jacobian, and Gauss quadrature) is implemented and verified; Tet4, sparse assembly, and the Newton-Raphson solver are still missing. Phases 3 and 4 and the static viewer have no code yet. Nothing in this repository claims that those planned phases are done.

## Problem

A nonlinear soft-tissue finite-element code can produce a plausible deformation while hiding a wrong tangent, a volumetric locking effect, or a fibre term that loads under pure dilatation. The difficult part is not rendering a ligament shape; it is proving that every stress and tangent is consistent, that the element passes a patch test, and that a synthetic loading scenario is reproducible from a fixed seed.

## Hard problem

**Build a verified nonlinear finite-element core for a synthetically generated ACL model, with a consistent material tangent, a conservative and convergent element formulation, and a reproducible Lachman-like or anterior-drawer loading scenario, without using clinical data or presenting the result as a medical tool.**

## Status

| Part | State |
| --- | --- |
| Offline C++17 CMake build, vendored Eigen 3.4.0 and doctest 2.4.11 | In place |
| Total-Lagrangian kinematics, decoupled volumetric/isochoric HGO constitutive model, finite-difference tangent check | Phase 1 complete |
| Hex8 shape functions, Jacobian, Gauss quadrature | Phase 2, implemented and verified |
| Tet4, sparse assembly, Newton-Raphson, Dirichlet and Neumann conditions, patch test | Planned, not implemented |
| Synthetic ACL mesh, fibre field, Lachman-like scenario | Planned, not implemented |
| CSV/JSON output, static viewer, convergence history | Planned, not implemented |

## Build and run

The build is offline. Eigen 3.4.0 and doctest 2.4.11 are vendored under `external/`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure
```

The full local verification pipeline is:

```bash
sh scripts/verify.sh
```

On Windows with MinGW the same commands work from a POSIX shell such as Git Bash. The target environment is an offline Linux desktop with GCC or clang, four cores, and 16 GB RAM. No internet, system package manager, GPU, Docker, database, or cloud service is required.

## Repository layout

```text
src/                    Current implementation headers and version source
  kinematics.hpp        Deformation gradient, right Cauchy-Green tensor, invariants
  constitutive.hpp      Strain energy, stress, material tangent, Cauchy stress
  elements.hpp          Hex8 shape functions, Jacobian, Gauss points and weights
  version.*             Small library version target
tests/                  doctest suite
docs/                   Roadmap, verification criteria, methods
scripts/verify.sh       Offline configure, build, and test pipeline
external/eigen/         Vendored Eigen 3.4.0, MPL-2.0
external/doctest/       Vendored doctest 2.4.11, MIT
data/                   Synthetic inputs only
results/                Generated outputs, not committed
```

The paths `src/assembler.hpp`, `src/solver.hpp`, `tests/test_unit_cube.cpp`, and `dashboard/` are design targets from the roadmap. They are not present as files in this repository yet.

## Formulation

The material model uses the multiplicative Flory split `F = J^(1/3) F_bar`, with `C_bar = J^(-2/3) C` and decoupled invariants `I1_bar = J^(-2/3) I1` and `I4_bar = J^(-2/3) I4`. The energy is separated as

```text
Psi(C) = Psi_vol(J) + Psi_bar(I1_bar, I4_bar)
Psi_vol(J) = (K / 2) (J - 1)^2
Psi_bar = (mu / 2) (I1_bar - 3)
        + (k1 / (2 k2)) (exp(k2 <I4_bar - 1>^2) - 1)
```

where `K` is the volumetric penalty, `mu` is the shear modulus, `k1` and `k2` control the exponential fibre reinforcement, and `<I4_bar - 1>` is the Macaulay bracket evaluated on the isochoric fibre stretch. This avoids loading the fibres under purely volumetric dilatation and reduces the risk of volumetric locking. The second Piola-Kirchhoff stress and the fourth-order material tangent are derived analytically through `C_bar(C)` and the Lagrangian deviatoric operator `DEV[X] = X - (1/3)(X:C) C^-1`. The full derivation is documented in `src/constitutive.hpp`.

A known and documented property: the Macaulay bracket makes `Psi_bar` C1 but not exactly C2 at `I4_bar = 1`, the reference state. Stress is continuous there, while the tangent has a bounded jump of size `4 k1`. This is a property of the model, not an implementation error, and it is tested explicitly in `tests/test_material_point.cpp`.

## Roadmap

| Cycle | Phase | Deliverable |
| --- | --- | --- |
| 0 | M0 | Offline build, vendored dependencies, version target, test harness |
| 1 | Phase 1 | Kinematics, decoupled HGO material model, finite-difference tangent check |
| 1 | Phase 2 | Hex8 element and Gauss quadrature verified; Tet4, assembly, Newton next |
| 2 | Phase 3 | Synthetic ACL mesh, fibre field, Lachman-like scenario |
| 3 | Phase 4 | CSV/JSON output, static viewer, convergence history, final report |

Details and exit criteria are in [`docs/roadmap.md`](docs/roadmap.md), [`docs/verification.md`](docs/verification.md), and [`docs/methods.md`](docs/methods.md).

## Verification policy

1. Finite differences check every analytic tangent before it is used in an assembly.
2. A patch test checks element completeness before a structural case is claimed.
3. Analytic or synthetic references come before any visual comparison.
4. Every reported number must be reproducible by a named test or `scripts/verify.sh`.
5. A failed target is reported with the measured value and the reason; it is not hidden by tuning.

Current local evidence: CTest 1/1 passed and doctest reported 25 cases, 963 assertions, 0 failures on Windows/MinGW. The target Linux baseline is still pending. The Phase 1 subset accounts for 873 of those assertions; the remaining 90 belong to the 8 Hex8 and quadrature cases.

## Scope and limits

- Units are consistent: millimetres, newtons, and MPa.
- Only analytic or synthetic data with fixed seeds are used.
- No clinical images, patient geometries, medical histories, or real personal or financial data are used.
- No authentication material is included in the repository.
- No machine learning, trained models, GPU code, Docker, internet access, or system package manager is required.
- This is not a clinical device and makes no medical claim.
- The project has its own approval and its own AI-use disclosure, independent of the other simulation projects.

## AI-use disclosure

An AI assistant helped draft repository documentation, test structure, and review notes. The author reviewed the generated material, ran the build and test suite, and is responsible for the submitted work. No unverified numerical result is presented as evidence.

## License

MIT. See [`LICENSE`](LICENSE). Third-party notices are in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
