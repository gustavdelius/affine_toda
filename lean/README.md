# Formal proofs for the affine Toda book

Both Lake projects pin Lean 4.36.0 and the same revisions of Mathlib and Tau Ceti. Each has its own manifest and can be built independently.

| Book | Proofs and scope | Checks |
|---|---|---|
| Parts I–VIII | [Chapter index](affine_toda/BOOK.md) and [library guide](affine_toda/README.md) | [2,450 theorem audits](../code/check_affine_lean.py) |
| Part IX | [Lattice and continuum guide](toda_lattice/README.md) and [statement comparison](../briefs/toda_ix_lean_statement_check.md) | [1,272 theorem audits](../code/check_toda_lean.py) |
| Cyclic specialization | [Finite-volume convergence for cyclic charges](CyclicVolume.lean) | The last line prints the axioms of `Toda.NN.Grid.cyclic_finite_volume`. |

## Reproduction

With elan, Git and Python 3.11 or later, run from the repository root in Bash. The build uses the checked-in manifests. The two verification scripts rebuild the sources and check the recorded axioms. They can take several minutes with the external dependencies already cached.

```bash
set -e
(
  cd lean/affine_toda
  lake exe cache get
  lake build
  python3 -u ../../code/check_affine_lean.py
)
(
  cd lean/toda_lattice
  lake exe cache get
  lake build
  lake env python3 -u ../../code/check_toda_lean.py
)
```

For the book checks alone, run `python3 check-refs.py` and `python3 code/check_affine_lean.py --links-only`. The first resolves the book references and source paths. The second checks the theorem names in Parts I–VIII. Matching a theorem to its printed statement still requires reading the definitions and hypotheses.

## Cyclic specialization

[CyclicVolume.lean](CyclicVolume.lean) combines the [cyclic root coordinates](affine_toda/TodaClassical/Coordinates.lean) and the [finite-volume limit](toda_lattice/FiniteVolume.lean). For $h\ge 2$ the cyclic roots lie in a real space of dimension $h-1$, have squared norm two and carry unit marks. The theorem specializes the convergence of the partition and correlation series and their normalized ratio below $2\pi$. It retains the mesh and insertion hypotheses.

After building both projects, run from the repository root in Bash. This adds the compiled cyclic modules to the import path only for this check.

```bash
(
  cd lean/toda_lattice
  lake env bash -c 'LEAN_PATH="$PWD/../affine_toda/.lake/build/lib/lean:$LEAN_PATH" lean -DwarningAsError=true ../CyclicVolume.lean'
)
```

The expected axiom list is `[propext, Classical.choice, Quot.sound]`.
