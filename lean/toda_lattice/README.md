# Finite-volume affine Toda theory

For the continuum Hamiltonian at small coupling start at
[FullHamiltonian.lean](FullHamiltonian.lean). The theorems
`Toda.Cylinder.Sine.Schedule.full_hamiltonian` and `same_evolution`
are described in the section on the full-sequence evolution below.
Their mesh sequences exist only for rational spatial length.

Start at [Existence.lean](Existence.lean). The theorem
`Toda.Cluster.finite_volume_existence` gives both the partition
series and the series with insertions, and the normalized Wick integral.
Its inputs include the threshold over all multisets of species with
positive denominator, the external-charge test, squared root norms at
most two and a pair of roots with inner product at most −1.
[Threshold.lean](Threshold.lean) reduces these conditions to the
strict inequalities below. [Minimum.lean](Minimum.lean) proves the
infimum is attained and lies between 2π and 4π.

For general charge families see [TodaWindow.lean](TodaWindow.lean). The theorem
`Toda.Cluster.toda_window` proves convergence of the normalized
Wick-ordered Gaussian integral, positivity of the continuum coefficients
and convergence of the series throughout the strict collapse window.
It assumes positive activities, root norms squared at most two,
0 < β² < 4π and the strict inequalities `NoCollapse` on finite multisets
of roots with at most one fixed insertion. It does not assume a cluster
estimate. The classification of thresholds by affine root system is
outside this statement.

[WideWindow.lean](WideWindow.lean) gives the general finite-volume limit
for arbitrary finite charge families including zero activities, the
convergence of each coefficient and integrability. The cylinder has
fixed positive lengths. The lattice sequence consists of square grids
fitting both lengths exactly. Insertions are at the centres of the
cells containing fixed, distinct interior points.

## The smaller window

The theorem in [FiniteVolume.lean](FiniteVolume.lean)
`Toda.NN.Grid.finite_volume` proves convergence of the finite-volume
pointwise Wick-ordered Coulomb gas and vertex correlations for β² < 2π,
on square meshes fitting the two fixed lengths exactly. It allows finite
families of real charges with root norms squared at most two, non-negative
activities, and distinct interior insertions with β²‖w‖² < 4π.
The external sites are the centres of the cells containing the insertions.
[PositiveTerms.lean](PositiveTerms.lean) includes strict positivity for
positive activities and a nonempty set of species. [WickSeries.lean](WickSeries.lean)
identifies the coefficients and normalized ratio with the finite Gaussian
formulation, retaining coincident-site pairs.

### Lattice Green function

* [Resolvent.lean](Resolvent.lean) to [FourierGreen.lean](FourierGreen.lean)
  give the one-dimensional Dirichlet inverse and prove the finite cosine
  expansion for the actual inverse matrix in [Cylinder.lean](Cylinder.lean).
* [GreenLog.lean](GreenLog.lean) proves G1 including the diagonal, by
  splitting at the inverse separation. The two large-frequency estimates
  use Abel summation in time and exponential decay in space.
* [GreenLimit.lean](GreenLimit.lean) proves G2 for arbitrary converging
  interior sites with distinct limits. [ModeLimit.lean](ModeLimit.lean)
  defines the continuum Green kernel by the symmetric Fourier series.
  No alternative characterization via distributional PDEs is assumed
  or proved. [Truncation.lean](Truncation.lean) controls the two limits.
* [WallImage.lean](WallImage.lean) and [DiagonalGreen.lean](DiagonalGreen.lean)
  prove G3 and G4, including a sharper upper bound in terms of the smaller
  distance to the walls. [DiagonalSum.lean](DiagonalSum.lean) gives a lower
  bound for every partial sum on the diagonal.
* [OffDiagonal.lean](OffDiagonal.lean) proves the off-diagonal lower bound.
  [BallExit.lean](BallExit.lean) controls the exit mass and support.
  [BallGreen.lean](BallGreen.lean) proves G5 for balls away from the walls
  and an upper bound for arbitrary balls intersected with the cylinder.
* [SmallCoupling.lean](SmallCoupling.lean) isolates the convergence proof
  given G1 and G2. The final theorem supplies both from the above results.

### From the pointwise bound to the limit

* [Majorant.lean](Majorant.lean) and [Cells.lean](Cells.lean) use Newton
  with repeated labels. G1 gives the pointwise Wick estimate.
  [CellIntegral.lean](CellIntegral.lean) puts it in the exact form used
  by the nearest-neighbour integral. [Distinct.lean](Distinct.lean)
  excludes the diagonals using that integral at exponent one half.
* [Series.lean](Series.lean) proves summability with the shifted factorial.
  [Convergence.lean](Convergence.lean) proves dominated convergence and
  Tannery's theorem for densities with this majorant.
* [Species.lean](Species.lean) uses activities z times the multiplicities
  and arbitrary real vector charges. [Mesh.lean](Mesh.lean) identifies
  each coefficient with the exact lattice sum and [MeshBound.lean](MeshBound.lean)
  controls all species at once. [Continuum.lean](Continuum.lean) and
  [Correlations.lean](Correlations.lean) prove convergence and normalization.
* [Bins.lean](Bins.lean) and [Grid.lean](Grid.lean) construct the square
  cells for a sequence of meshes fitting both fixed periods exactly.
  Fixed insertions use the site of their containing cell.

## Larger charges

[NthNeighbour.lean](NthNeighbour.lean) proves the m-th neighbour estimate
for all m ≥ 1 and 0 ≤ γ < 2m/(m+1) with the exponent γ/2 on N!.
[NthRadius.lean](NthRadius.lean) takes the minimum of the cap and the
outer radii of all m-element subsets of the other labels. The proof
averages over all integration orders using [OrderAverage.lean](OrderAverage.lean)
and [AverageIntegral.lean](AverageIntegral.lean). It uses no spanning-tree
enumeration.

[Units.lean](Units.lean) constructs the partition into maximal tight sets.
[Tightness.lean](Tightness.lean) proves the m-th neighbour bound for a
capped pseudometric, allowing repeated sites and fewer than m neighbours.
[Overlap.lean](Overlap.lean) proves the exact overlap identity and
non-negativity for arbitrary Dirichlet regions.
[UnitMajorant.lean](UnitMajorant.lean) bounds the Wick interaction for a
partition with a common radius on each part. It keeps both signs of the
inner product. The constant uses a common upper bound on charge norms and
the number of other labels in each part.
[SignedMajorant.lean](SignedMajorant.lean) replaces the signed pairs by
one nonnegative number per label, subject to a lower bound on the larger
of the two numbers for every pair. [SignedBound.lean](SignedBound.lean)
proves the finite subset inequality by successive contractions.
[PairScale.lean](PairScale.lean) checks the required logarithmic triangle
inequality at the walls. [ChargeBudget.lean](ChargeBudget.lean) expresses
the subset conditions using the total charge of each subset.
[UnitRadii.lean](UnitRadii.lean) and [SiteUnits.lean](SiteUnits.lean)
construct the lattice units and their smearing radii.
[ScoreBudget.lean](ScoreBudget.lean) treats the fixed insertions as
predecessors in every integration order. The pointwise estimate
`Toda.Cluster.order_majorant` in [WeightedOrders.lean](WeightedOrders.lean)
controls a normalized power of a single assignment of charges by an
average of triangular products. The hypotheses on that assignment are
given in `Admissible`.

[Nested.lean](Nested.lean)
proves the signed nested-scale integral by recursion over forests, with
one reciprocal gap per node. [Window.lean](Window.lean) derives convergence
from G2 (now proved for the square grid) and bounds at two moments, one and one strictly above one.
[ClusterMoment.lean](ClusterMoment.lean) includes the activities and
the Taylor factorial in both sides of the estimate. A fixed prefactor
allows for external insertions even at zero particles. [OrderedMoment.lean](OrderedMoment.lean)
integrates the triangular products. [UniformCluster.lean](UniformCluster.lean)
sums over assignments of species and proves the cluster estimate on
meshes covering the insertions. [CollapseGap.lean](CollapseGap.lean) and
[FiniteGap.lean](FiniteGap.lean) obtain a common strict bound on the
charge deficit from the individual inequalities. [WideWindow.lean](WideWindow.lean)
chooses the parameters and applies the convergence and ratio theorems
to the eventual tail of the sequence.

## Transfer operator

[TodaTransfer.lean](TodaTransfer.lean) proves
`Toda.Cylinder.transfer_vacuum` for arbitrary nonnegative site activities.
The reference measure is the Dirichlet spatial Gaussian at one time
slice. The kinetic factor is exp(−‖x−y‖²/2). This fixes the scalar
normalization of the operator and hence the additive energy constant.

[Wave.lean](Wave.lean), [Waves.lean](Waves.lean) and
[WeakKernel.lean](WeakKernel.lean) identify the matrix elements of the
operator on complex L² with the double integral against the transfer
kernel. [PlanePair.lean](PlanePair.lean) and [TraceBound.lean](TraceBound.lean)
prove compactness and the trace-class criterion via a uniform bound
of one for all pairs of finite orthonormal systems.
[Parity.lean](Parity.lean) and [ParityPair.lean](ParityPair.lean) give
the field parity and antilinear symmetries on equivalence classes.

[PositivePair.lean](PositivePair.lean) proves a positive lower bound
on spectral growth using the strictly positive Coulomb-gas overlaps.
[MajorVector.lean](MajorVector.lean), [ConeRadius.lean](ConeRadius.lean)
and [ConeOrder.lean](ConeOrder.lean) force the spectral radius into
the spectrum. [PairVacuum.lean](PairVacuum.lean) proves the real
vacuum eigenvalue and the energy bound.

## Cyclic trace identity

[CyclicTrace.lean](CyclicTrace.lean) proves `Toda.Cylinder.cyclic_trace`
for the same transfer operator, with any positive number of time slices.
The free trace is strictly positive. Dividing the interacting trace by
it gives the normalized Gaussian partition function. Combining this
calculation with Coulomb-gas positivity, `Toda.Cylinder.trace_positive`
proves strict positivity of every positive power trace.

* [NuclearTrace.lean](NuclearTrace.lean) uses Tau Ceti's nuclear norm
  to bound the operator by one and prove that all positive powers are
  nuclear. [DiagonalTrace.lean](DiagonalTrace.lean) computes the trace
  by integrating the rank-one expansion. `Toda.Cylinder.step_basis`
  proves absolute convergence and equality with this trace in every
  Hilbert basis.
* [OpenChain.lean](OpenChain.lean), [TraceCycle.lean](TraceCycle.lean)
  and [PeriodicTrace.lean](PeriodicTrace.lean) expand the powers, close
  the chain and pair the two half-potentials at each slice.
* [Density.lean](Density.lean), [VolumeLaw.lean](VolumeLaw.lean) and
  [GaussianLaw.lean](GaussianLaw.lean) identify the Gaussian densities
  up to positive constants. [SliceEnergy.lean](SliceEnergy.lean) splits
  the cylinder energy into spatial and temporal terms. This gives the
  common normalization in [SliceRatio.lean](SliceRatio.lean).

## Alternative spectral argument

[Normalization.lean](Normalization.lean) checks the parity of the Toda
multiplier, its factorization into half steps and the free normalization.
[Transfer.lean](Transfer.lean) and [Symmetry.lean](Symmetry.lean) prove the
abstract adjoint and Krein identities, conjugation of the spectrum, and
equality of the ranks of the generalized eigenspaces under an antilinear
involution. [Vacuum.lean](Vacuum.lean) proves the positive-radius result for
absolutely summable lists with positive power sums by Cesàro averaging.
`Toda.Cylinder.lattice_vacuum` supplies positivity from the lattice proof
assuming absolute summability and the equality of the spectral power sums
with the Gaussian integrals multiplied by the free trace. The identification
of the operator trace with the sum of eigenvalues (Lidskii’s theorem)
remains unformalized. The direct proof above uses neither this identity
nor summability of an eigenvalue list.

## Sharpness of the UV threshold

[RootThreshold.lean](RootThreshold.lean) evaluates the multiset minimum
for simply-laced and mixed-length affine data. [AffineData.lean](AffineData.lean)
derives the relation on multiplicities from linear independence after
deleting a node. Individual Dynkin diagrams are not encoded here.
[Divergence.lean](Divergence.lean) proves that the pointwise Wick series
diverges at and above this minimum. The proof counts separated dyadic
shells on the lattice. See [audit-sharp.txt](audit-sharp.txt).

## Reflection on an even time circle

[Reflection.lean](Reflection.lean) defines the glued integral using two
boundary slices and two independent lists of interior fields. The free
OS form is positive semidefinite. [Twist.lean](Twist.lean) proves the
Toda identity with parity on the second argument.
[BoundaryForm.lean](BoundaryForm.lean) realizes it in the complex L² space
of the cuts for bounded continuous observables. See
[audit-reflection.txt](audit-reflection.txt).

## VII. Reflected continuum correlations

`reconstruct_limit` in `Reconstruction.lean` gives a Hilbert space with a
fundamental symmetry for each countable family of words satisfying the
pairwise external tests. Its matrix elements are the limits of the
normalized Wick integrals on the meshes of `finite_volume_existence`.
`TimeReflection`, `Relabel` and `Words` establish symmetry of the continuum
kernel. `Pivots` and `GramFactor` eliminate each row in two steps, including
isotropic rows. `GramSpace` and `GramSpan` give a signed complex ℓ²
realization, invariant closed span and a separating family. No assertion
of independence of the Hilbert topology from the choices is made.

## VIII. Time translation and Hamiltonian reconstruction

* `Thermal.lean` proves the finite-circumference limit of the normalized
  Tau Ceti trace ratio with the scalar Wick correction and of its logarithm.
* `time_balance`, `shift_operator` and `generator` treat translations of the
  word kernel. The infinitesimal result requires norm-Cauchy difference
  quotients on a mesh. `compact_period` shows the obstruction to compact
  periodic shifts on an infinite-dimensional closed span.
* `Cutoff` in `Blocks.lean` uses the Gaussian slice operators of
  `transfer_vacuum`. Its approximation data include embeddings, left
  inverses and scalar normalization. `continuum_vacuum` proves convergence
  of the energies under norm convergence to a nonzero operator at fixed
  duration and uniform control of the normalized powers.
* `Evolution` and `Approximation` spell out the hypotheses on the
  half-line semigroup and its lattice approximants at reciprocal integer
  times. `hamiltonian_vacuum` constructs a common unit eigenvector and
  proves minimality in real part among generator eigenvalues. With
  compatible parity, `reflects_limit`, `krein_graph`, `closed_generator`
  and `dense_domain` identify the generator with its Krein adjoint.
  The single-sequence approach below constructs an evolution at small
  coupling without the relative power bound of this criterion.

## Uniform stability

For fixed Wick reference circumference and spatial length, `toda_stable` bounds every power of the normalized transfer step uniformly along the mesh sequence when β² < 2π. `radius_bounds` compares its scaled radius to the free vacuum fraction and the gas with equally weighted charge signs. The proof uses the direct lattice vacuum and the cyclic trace calculation. It does not assume an interacting semigroup. See `AuditStability.lean`.

## Vacuum from norm convergence

`compact_control` proves spectral persistence using the maximum principle. `NormLimit.hamiltonian_vacuum` only requires a positive lower bound on the radii at time one in addition to the semigroup and norm limits. `wick_vacuum` obtains this lower bound from the free comparison when the free vacuum energy is set to zero. The reciprocal-time approach still requires a common evolution and norm convergence. See `AuditSpectrum.lean`.

## One refining sequence

`grid_wick` derives the semigroup law, continuity, Krein symmetry and the vacuum from vector convergence along varying times and collective compactness at time one for parity-compatible Wick blocks. The block times must tend to zero through reciprocal integers. See `AuditGrid.lean`.

## Short times

For squared charge lengths below 4π, the interacting and free powers in the fixed-cylinder normalization approach each other in operator norm uniformly as the elapsed time tends to zero. `comparison_time` gives the explicit Schwarz bound and `short_limit` the limit along a refining sequence. See `AuditShort.lean`.

## Matrix elements and the free evolution

`Toda.OS.Refinement.toda_reconstruction` in `WickHamiltonian.lean` works with reference circumference one and a sequence of square meshes in a common Hilbert space. Its remaining analytic inputs are free continuity at zero, free compactness at positive times and convergence of the interacting matrix elements at positive times. It assumes contractive, parity-compatible embeddings and left inverses. It derives the semigroup, symmetry and a closed, densely defined Krein self-adjoint generator with a real minimal vacuum energy. It does not construct the embeddings or prove these inputs. See `AuditWeak.lean`.

## Free occupation coordinates

`Sine.basis` diagonalizes the actual spatial Dirichlet form. `Sine.gram`, `Sine.evolution` and `Sine.total` construct a total family of coherent vectors. `Sine.model_exists` embeds each row isometrically in occupation coordinates with any injective labelling. `Sine.Model.diagonal` and `Sine.Model.parity` act on all row vectors. `Sine.share_bounds` gives the uniform free vacuum fraction for any positive reference period. The namespace is `Toda.Cylinder.Sine`. See `AuditFreeModes.lean`.

## A subsequential continuum Hamiltonian

`Toda.Cylinder.Sine.Schedule.hamiltonian_subsequence` in [SubsequenceToda.lean](SubsequenceToda.lean) constructs a positive-time compact evolution along a subsequence of any refining sequence of square meshes. The spatial length is fixed and the Wick reference circumference is one. `Schedule.rational` gives such meshes for every positive rational length. The theorem takes finitely many charges βαⱼ with ‖αⱼ‖² ≤ 2, β² < 2π and positive activities. It gives operator norm convergence at positive times, strong convergence at zero, a closed densely defined Krein self-adjoint Hamiltonian and a real vacuum energy minimal in real part among eigenvalues. The normalized lattice energies converge to it on this subsequence.

`CommonRows.lean` embeds the slices in the closure of their nested occupation spaces. `CommonSign.lean` identifies their parities. `FreeContinuity.lean` and `FreeSmoothing.lean` prove the two free estimates. `TimeLimit.lean` and `TightToda.lean` extract a common subsequence by compactness at countably many times and continuity at zero. Convergence of interacting matrix elements is a consequence. The full-sequence result below proves uniqueness. Identification with the continuum gas correlations remains open. See [AuditCommon.lean](AuditCommon.lean).

## Full-sequence free limit and a test for interacting uniqueness

`Model.onto` and `exact_share` prove the exact free product formula. `Schedule.free_evolution` gives the limit along the entire schedule with explicit matrix elements for finite-mode coherent vectors. See [FullModes.lean](FullModes.lean), [ExactHeat.lean](ExactHeat.lean) and [FreeEvolution.lean](FreeEvolution.lean).

For the interacting problem, `Schedule.hamiltonian_of_orders` in [OrderHamiltonian.lean](OrderHamiltonian.lean) gives the full-sequence conclusion under convergence of each strictly positive Taylor order at short reciprocal times. Cauchy's estimate controls the tail uniformly in the cutoff. The zeroth order has been proved. `Schedule.probe_order` in [SlabCoefficient.lean](SlabCoefficient.lean) expresses every order as an explicit nonnegative sum over half rows, sites and species. `Schedule.grid_of_densities` in [SlabCriterion.lean](SlabCriterion.lean) reduces convergence to a comparison with the periodic density and pointwise limits at almost every tuple. The namespace for these results is `Toda.Cylinder.Sine`. See [AuditUniqueness.lean](AuditUniqueness.lean).

[The covariance comparison](SlabLimit.md) gives the analytical argument for these hypotheses and links to its Lean proofs.

## Periodic and open covariances

[SpatialGreen.lean](SpatialGreen.lean) inverts the cylinder Laplacian mode by mode. [ShiftCov.lean](ShiftCov.lean) identifies the free contraction of two point insertions. Their covariance difference is uniformly bounded up to half the circumference and converges even on the diagonal. See `delta_bound` in [ImageIdentity.lean](ImageIdentity.lean) and `Schedule.delta_limit` in [DeltaLimit.lean](DeltaLimit.lean). [ShiftLimit.lean](ShiftLimit.lean) gives the component bounds and limits. [ImageWick.lean](ImageWick.lean) compares the open quadratic factor with the periodic Wick interaction for any finite list, with bounds and convergence of the correction exponent. The audit is [AuditImages.lean](AuditImages.lean).

## Full-sequence interacting reconstruction

In `Toda.Cylinder.Sine.Schedule`, [FullHamiltonian.lean](FullHamiltonian.lean) proves `full_hamiltonian` for β² < 2π on any refining square-mesh schedule at fixed length and reference circumference one. The hypotheses are precisely the mesh, charge and activity conditions. The evolution converges in norm at positive times and strongly at zero. The closed densely defined Krein self-adjoint generator has a real eigenvalue minimal in real part among its eigenvalues. The scaled lattice vacuum energies converge to it.

[OrderedSum.lean](OrderedSum.lean) regroups repeated choices of half rows. [IntervalSum.lean](IntervalSum.lean) expresses the coefficient as a quadrature. [RatioBound.lean](RatioBound.lean) proves domination by the periodic gas and [IntervalPoint.lean](IntervalPoint.lean) proves convergence of the cell values away from collisions, walls and two endpoint time slices. [DensityLimit.lean](DensityLimit.lean) discharges `SlabDensities` and the positive-order hypothesis. [Interleave.lean](Interleave.lean) compares limits on different schedules. See [AuditInterval.lean](AuditInterval.lean).

Simplicity of the vacuum, identification of periodic continuum correlation functions with interacting thermal traces and removal of the spatial walls remain outside this result.

## Checking the proofs

To check all stages, run `lake exe cache get`, `lake build` and then
`lake env python3 ../../code/check_toda_lean.py` from this directory.
The script compiles into a temporary directory and compares the
audits with their recorded outputs, including [audit-trace.txt](audit-trace.txt).

## Earlier stages

See [Milestone II](MilestoneII.md) for the lattice Newton theorem, nearest-neighbour estimate and full verification instructions. The original Milestone I notes follow.

# Finite-lattice existence and Coulomb-gas positivity

Independent Lean check by Codex (GPT-6), 14 December 2026.
Book revision `18e92625cbaf31382322a1ae06ac04d6692bf8e4`, Part IX,
`part9-foundations/45-lattice.qmd`, statements `thm-bounded-weight` and
`thm-coulomb-gas`. The finite-lattice Wick convention is from
`part9-foundations/46-continuum-thresholds.qmd`.

## Reading the formalisation

Start with `Toda.Cylinder.existence` in [Cylinder.lean](Cylinder.lean) and
`Toda.Cylinder.coulomb_gas_formula` in [TodaLattice.lean](TodaLattice.lean).
The latter equates the complex integral to the real series in the book,
proves absolute convergence, and puts its value in (0, 1].

* `T` and `W` give Nₜ = T + 1 and Nₓ = W + 2. The spatial indices start
  at zero for the first interior column. Time advances by one modulo Nₜ.
  Each forward bond contributes once, including on small periodic lattices.
* `R` indexes components. `J` indexes species, including the affine one.
  Supply `q j = β • α j` and real multiplicities `n j ≥ 0`. The proof
  applies to any finite family of real charge vectors.
* The free law is Mathlib's centred multivariate Gaussian. Its covariance
  is the inverse Dirichlet Laplacian tensored with the component identity.
  The proof builds the gradient, identifies the scalar kinetic form with
  the squared differences, proves injectivity, and checks the inverse and
  the actual covariance. It uses the covariance definition of the Gaussian.
  There is no separate change-of-variables proof of its Lebesgue density.
* `Toda.lattice_weight` identifies the interaction with the exponential
  of the sum of the activities a² nⱼ zᵤⱼ times the vertex minus one.
  `Cylinder.positivity` allows non-uniform non-negative fugacities.
* [Gas.lean](Gas.lean) integrates the Taylor series by dominated convergence.
  A word of length N in the alphabet of site-species pairs gives the ordered
  charge configuration. Its Gaussian factor is in (0, 1]. Each weighted
  coefficient is non-negative and at most (∑ b)ᴺ/N!, where b is the activity.
  A zero fugacity can make a coefficient zero. The N = 0 contribution is
  strictly positive even with external charges.
* `Cylinder.inserted` treats a product of vertices at arbitrary sites.
  `Toda.vertex_correlations` gives strict positivity after division by the
  partition function. The general formula uses the total external source.
* [Sites.lean](Sites.lean) expands the quadratic form into the pair sum.
  `wick_nonneg` allows substitution of `wickFugacity` in both lattice theorems.
  `wick_coefficient` and `wick_moment` show that pointwise Wick ordering
  removes only the diagonal particle indices, including for repeated sites.

These first-stage results concern fixed lattice spacing and finite volume.
The field-space weight can be complex.

## Reproduce

The package pins Lean 4.36.0, Mathlib
`fc4f59e577feb1a4956671bc04ac18aaaf8cd842` and Tau Ceti
`d91980bdc255e6e50506be147ad9bcb88eb9fcc0`. From this directory
with Lake and the pinned dependencies available, run

```sh
lake exe cache get
lake build
lake env lean Audit.lean
```

The recorded check used the Lean compiler directly with prebuilt Mathlib.
For the same check, set `PACKAGES` to a Lake packages directory containing
this revision and its compiled dependencies, then run in Bash

```bash
set -e
export LEAN_PATH="$PWD:$(printf '%s:' "$PACKAGES"/*/.lake/build/lib/lean)"
for module in Gas Sites Cylinder TodaLattice; do
  lean -DwarningAsError=true -o "$module.olean" "$module.lean"
done
lean -DwarningAsError=true Audit.lean
```

[Audit.lean](Audit.lean) prints the transitive axioms of all 54 theorems.
The [recorded output](audit.txt) lists only `propext`, `Classical.choice`
and `Quot.sound` for every theorem. No proof placeholders or extra axioms
are used.
