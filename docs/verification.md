# Verification criteria

This file states what "done" means. Tolerances marked *proposed* are frozen in the test that enforces them before the phase is claimed.

## Reference policy

1. Analytic or synthetic reference first.
2. Finite differences check every analytic tangent.
3. A patch test checks element completeness before structural results are claimed.
4. Every reported number must be reproducible by `scripts/verify.sh` or a named test.
5. A benchmark number produced on other hardware is not presented as target-platform evidence.

## Baseline evidence

| Item | Evidence |
| --- | --- |
| Offline CMake configure and build with vendored Eigen and doctest | `scripts/verify.sh` |
| doctest suite green | `ctest --test-dir build --output-on-failure` |
| Phase 1 kinematics, constitutive law, and tangent checks | `tests/test_kinematics.cpp`, `tests/test_material_point.cpp` |
| Hex8 shape functions, Jacobian, and quadrature | `tests/test_elements.cpp` |

Current local evidence, measured on Windows/MinGW:

```text
CTest: 1/1 passed
doctest: 25 cases, 963 assertions, 0 failures
Phase 1 subset: 873 assertions
Hex8 and quadrature subset: 90 assertions in 8 cases
```

The target Linux desktop baseline is still pending.

## Acceptance criteria

| ID | Case | Reference | Tolerance | Phase |
| --- | --- | --- | --- | --- |
| V1 | Kinematic invariants | Analytic deformation gradients | fixed in test | 1 |
| V2 | Material stress and tangent | Central finite differences | fixed in test | 1 |
| V3 | Hex8 shape functions and Jacobian | Partition of unity and analytic Jacobian | fixed in test | 2 |
| V4 | Tet4 shape functions and Jacobian | Partition of unity and analytic Jacobian | fixed in test | 2 |
| V5 | Unit-cube patch test | Constant-strain analytic field | displacement and stress below fixed bounds | 2 |
| V6 | Uniaxial tension and simple shear | Analytic or synthetic reference | stress error below fixed bound | 2 |
| V7 | Lachman-like synthetic scenario | Fixed-seed reproducibility and convergence log | deterministic output hash | 3 |
| V8 | Output provenance | CSV/JSON schema and seed record | exact field match | 4 |

## What does not count

- A screenshot without the CSV or JSON that produced it.
- A tangent without a finite-difference check.
- An element without a patch test.
- A nonlinear solve without a convergence log and stopping criterion.
- A clinical claim of any kind.
- A large benchmark number produced on hardware other than the stated target.

## Reproduce

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure
```

or:

```bash
sh scripts/verify.sh
```
