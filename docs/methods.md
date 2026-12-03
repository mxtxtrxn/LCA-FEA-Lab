# Methods

This file records the numerical formulation. Phase 1 and the Hex8 part of Phase 2 are implemented; assembly, Tet4, and the Newton solver are planned.

## Kinematics

The code uses a total-Lagrangian description. For a displacement field `u`, the deformation gradient is

```text
F = I + Grad(u)
C = F^T F
J = det(F)
I1 = tr(C)
I4 = a0 . C a0
```

where `a0` is the unit fibre direction in the reference configuration. The implementation stores `F`, `C`, `J`, `I1`, and `I4` in `src/kinematics.hpp`.

## Volumetric and isochoric split

The Flory split is

```text
F = J^(1/3) F_bar
C_bar = J^(-2/3) C
I1_bar = J^(-2/3) I1
I4_bar = J^(-2/3) I4
```

The strain energy is

```text
Psi(C) = Psi_vol(J) + Psi_bar(I1_bar, I4_bar)
Psi_vol(J) = (K / 2) (J - 1)^2
Psi_bar = (mu / 2) (I1_bar - 3)
        + (k1 / (2 k2)) (exp(k2 <I4_bar - 1>^2) - 1)
```

The Macaulay bracket `<x>` is `max(x, 0)`. It is applied to `I4_bar - 1`, not to the raw `I4 - 1`, so fibres do not carry load under purely volumetric dilatation.

## Stress and tangent

The second Piola-Kirchhoff stress is `S = 2 dPsi/dC`. The fourth-order material tangent is `C = 2 dS/dC`. Both are derived analytically through the chain rule for `C_bar(C)` and the Lagrangian deviatoric operator

```text
DEV[X] = X - (1/3) (X : C) C^-1
```

The derivation is documented next to the implementation in `src/constitutive.hpp`. A central finite-difference check compares the analytic tangent with the numerical derivative of the stress on several synthetic deformation gradients, including an oblique fibre direction.

## Reference-state note

The Macaulay bracket makes `Psi_bar` C1 but not exactly C2 at `I4_bar = 1`, the reference state. The stress is continuous there, while the tangent has a bounded jump of size `4 k1`. This is an expected property of the HGO-type model and is tested explicitly in `tests/test_material_point.cpp`.

## Hex8 element

`src/elements.hpp` implements the eight-node isoparametric hexahedron. The shape functions are trilinear in the parent coordinates, the Jacobian is computed from the nodal coordinates at each Gauss point, and the reference element uses the standard eight-point Gauss rule. The current tests check partition of unity, the Jacobian, and quadrature behaviour.

## Planned assembly and solver

`src/assembler.hpp` will assemble the internal force vector and the consistent tangent matrix from element contributions. `src/solver.hpp` will implement incremental Newton-Raphson with load steps, Dirichlet and Neumann conditions, a documented stopping criterion, and a convergence log. The unit-cube patch test and the uniaxial and simple-shear benchmarks will be added before any synthetic ACL scenario is claimed.

## Units and determinism

The project uses millimetres, newtons, and MPa. All synthetic geometry and fibre fields use fixed seeds. Outputs will record the seed and the commands that produced them.
