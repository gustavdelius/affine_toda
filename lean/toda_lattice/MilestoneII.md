# Lattice Newton theorem and nearest-neighbour integrals

Independent Lean formalisation by Codex (GPT-6), 14 December 2026.
The local book revision is `18e92625cbaf31382322a1ae06ac04d6692bf8e4`.
The statements are `lem-newton` and `lem-nn-integral` in Part IX.
This project includes the [Milestone I sources](https://github.com/gustavdelius/affine_toda/tree/556a3be5e156b8bb07a4164adbf20d166e6a2cba/lean/toda_lattice).

## Newton theorem

[NewtonBound.lean](NewtonBound.lean) ends with `Toda.Cylinder.newton_bound`.
Time has T + 1 sites and space has W + 1 interior sites. The walls are W + 2
intervals apart. The theorem uses the periodic Euclidean metric and the
cap min(Lₜ,Lₓ)/4. It holds for arbitrary real vector charges and does not
need distinctness of the sites. In particular, a zero separation makes the
corresponding balls empty. The exterior maximum includes zero, so it is
defined even if every interior site is in the ball. For a nonempty exterior
Green-function non-negativity makes this the usual maximum.

1. [Exit.lean](Exit.lean) uses the negative part of a function to prove a
   comparison principle. Inverting the matrix with identity rows on the
   exterior solves the Dirichlet problem. Its exit weights are non-negative
   and sum to at most one.
2. [Newton.lean](Newton.lean) proves that spreading the charges leaves
   the cross terms unchanged when their supports are separated. Positivity
   of the Green matrix then gives the vector-charge inequality.
3. [LatticeNewton.lean](LatticeNewton.lean) proves the hypotheses for the
   discrete cylinder and checks the separation using the stated radii.
4. [Walk.lean](Walk.lean) identifies the finite Dirichlet solution with the
   limit of first-exit probabilities. The walk chooses each of the four
   directions with probability 1/4. A step into a Dirichlet row kills it.
   `byTime B y n` counts exits at y strictly before time n.

## Nearest-neighbour theorem

[CylinderIntegral.lean](CylinderIntegral.lean) proves
`Toda.NN.nearest_neighbour_integral` in the extended non-negative reals.
[Integrability.lean](Integrability.lean) gives the real-integral version
`Toda.NN.integral_bound`, including measurability and finiteness almost
everywhere. Both use the area measure on the product of a time circle and
the open spatial interval, and Euclidean distance with the shorter arc
in time. The universal constant is chosen before the number and positions
of the fixed insertions. Only the prefactor can depend on those insertions.
Both the N = 0 term and γ = 0 are included.

The proof uses two opposite orders of integration. Write m = N + M and
scale the inverse squared pair distances by 1/(m+1), with a floor of one
and the fixed distance cap. For each moving point, the larger of the two
ordered maxima sees the nearest point. The smaller still dominates its
interaction with all fixed points. The fixed points have positive mutual
separation, so at most one fixed point can be sufficiently close to any
one moving point. This lets the smaller maxima pay for the fixed factors,
up to a constant depending on the fixed configuration.

* [Orders.lean](Orders.lean) proves these product comparisons. Bounding a
  geometric mean by a sum reduces the integral to two ordered integrals.
* [Chain.lean](Chain.lean) integrates out the last point by induction.
  [Kernel.lean](Kernel.lean) bounds the area on which the scaled maximum
  exceeds t by a constant times 1/t, for t greater than one.
  [Tail.lean](Tail.lean) integrates that tail for 0 < γ < 1 and treats
  γ = 0 separately.
* [Scale.lean](Scale.lean) restores the original distances at cost
  (m+1)^(mγ/2). [Nearest.lean](Nearest.lean) uses
  (m+1)^m ≤ exp(m+1) m! to recover the required factorial exponent γ/2.

## Reproduction

Use Lean and Mathlib 4.35.0. The package pins the same revisions as
Milestone I. With Lake and the dependencies available, run

```sh
lake exe cache get
lake build
lake env lean Audit.lean
lake env lean AuditII.lean
```

The checks here used the Lean compiler directly with a prebuilt Mathlib
cache. With `PACKAGES` pointing to a Lake packages directory containing
the pinned compiled dependencies, the equivalent commands are

```bash
set -e
export LEAN_PATH="$PWD:$(printf '%s:' "$PACKAGES"/*/.lake/build/lib/lean)"
for module in Gas Sites Cylinder TodaLattice Exit Newton LatticeNewton Walk NewtonBound Chain Orders Tail Kernel Scale Nearest CylinderIntegral Integrability MilestoneII; do
  lean -DwarningAsError=true -o "$module.olean" "$module.lean"
done
lean -DwarningAsError=true Audit.lean
lean -DwarningAsError=true AuditII.lean
```

The two audit files cover the 54 Milestone I theorems and 68 new theorems.
See [Milestone I output](audit.txt) and [Milestone II output](audit-II.txt).
These results do not establish the continuum limit. That would also
require uniform lattice Green-function estimates, the multiple-occupancy
bound, the cell comparison and the convergence argument.
