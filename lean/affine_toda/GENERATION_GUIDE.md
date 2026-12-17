# Heat semigroups for cyclic solitons

This guide records the status at milestone 13. [Milestone 14](SCHATTEN_GUIDE.md) addresses the trace convention.

[Generation.soliton_exists and Generation.vacuum_exists](TodaGeneration/Existence.lean) construct the two heat semigroups required in [chapter 19](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L144-L173). This closes the existence hypothesis in [milestone 12](HEAT_GUIDE.md) for the cyclic one-soliton. [The resulting trace theorems](TodaGeneration/Result.lean) take only the physical parameters, regularity and positive time as inputs.

For $a_n^{(1)}$, let $h=n+1$, $m>0$, $a\ne0$ in $\mathbb Z/h$ and $\xi\in\mathbb C$. Regularity means that every single-soliton tau function stays nonzero for every real position. The physical space is
$$
E=\left\{v\in L^2(\mathbb R;\mathbb C)^h:\sum_j v_j=0\right\}
$$
with the maximum of the component norms. Write $A_W=-\partial_x^2+W$ on the [weak $H^2$ graph](TodaProof/WeakRoots.lean). Here $W$ is the vacuum mass matrix or the position-dependent soliton matrix.

### Existence and generation

For each of these matrices the evolution $U_W$ satisfies the identity at time zero, the semigroup law, strong continuity for $t\ge0$ and continuity in operator norm for $t>0$. The [generator statement](TodaHeat/Evolution.lean) is an equivalence for every $v,f\in E$,
$$
(v,f)\in\operatorname{Graph}(A_W)
\iff
\left.\frac{d}{dt}U_W(t)v\right|_{t=0+}=-f.
$$
Among evolutions with this graph, the semigroup is [unique at all nonnegative times](TodaGeneration/FreeUnique.lean). Lean functions here are defined on the real line, so values at negative times are deliberately left unspecified. [Generation.orbit_derivative](TodaGeneration/FreeOrbit.lean) gives the heat equation and preservation of the domain for graph data at every positive time.

1. [The scalar Green inverse](TodaGeneration/FreeScalar.lean) of $s-\partial_x^2$ has norm at most $1/s$ for $s>0$. Its range contains [all Schwartz functions](TodaGeneration/FreeDense.lean), using the explicit source $sf-f''$. The [componentwise inverse](TodaGeneration/FreePlane.lean) commutes with a bounded projection onto $E$, so it has dense range there and retains the same bound.
2. [Generation.Realizes.maximal](TodaGeneration/GenDissipative.lean) verifies maximal dissipativity for the real restriction of the free Laplacian on $E$. [Generation.generate](TodaGeneration/GenSemigroup.lean) applies Tau Ceti's Lumer–Phillips and bounded perturbation theorems, then recovers complex linearity from the generator. [The bounded matrix operators](TodaGeneration/Potential.lean) preserve $E$. No self-adjointness assumption is required for a complex shift.
3. [Orbit integration](TodaGeneration/LapGraph.lean) identifies the Laplace transform with the physical resolvent using strong continuity alone. On a vertical line $z=c+2\pi i y$ with $c$ sufficiently large, the [resolvent bound](TodaGeneration/Vertical.lean) is $M/(1+|y|)$ at frequency $y$. The [Fourier transform](TodaGeneration/SmoothFourier.lean) of $t e^{-ct}U_W(t)v$ extended by zero is the square of this resolvent applied to $v$. The integrable bound $M^2\|v\|/(1+|y|)^2$ gives a modulus of continuity uniform on the unit ball by [Fourier inversion](TodaGeneration/SmoothResult.lean). This supplies positive-time norm continuity without assuming it when taking the Laplace integral.
4. Any two evolutions for the same graph have the same operator Laplace transform for sufficiently large real parameters. [Generation.operator_unique](TodaGeneration/FreeUnique.lean) applies scalar Laplace uniqueness to continuous linear functionals. Hahn–Banach separates distinct operators, so the evolutions agree for all positive times. At zero both are the identity.

This proof uses the cyclic resolvent bounds and Tau Ceti's generation theorems. The chapter's general numerical-range estimate and sectorial contour representation are outside the scope of this argument.

### Consequences for the relative heat trace

Put $M_b=2m\sin(\pi b/h)$ and $\kappa_b=M_b\cos(\pi(a-b)/h)$ using standard representatives. For the soliton and vacuum semigroups $U$ and $V$ constructed above, [Generation.cyclic](TodaGeneration/Result.lean) proves
$$
\operatorname{Tr}(U(t)-V(t))=\sum_{b\ne0}
 e^{-t(M_b^2-\kappa_b^2)}\operatorname{erf}(\kappa_b\sqrt t),
\qquad t>0.
$$
The same file proves the continuum phase-integral and grouped error-function versions, including signed meromorphic orders. It also shows that the difference between the heat operators for any two regular shifts of the same soliton is trace class with trace zero. These are relative traces. No separate finite trace of either whole-line heat operator is asserted.

The [trace convention](HEAT_GUIDE.md#meaning-of-trace-class) uses bounded pairings with finite-rank contractions and a common limit of all admissible partial traces. [Milestone 14](SCHATTEN_GUIDE.md#two-characterizations-of-trace-class) proves equivalence with summability of singular values in the Hilbert norm. The results here concern cyclic one-solitons. They do not extend the formula to all systems covered by the general hypotheses in the chapter.

[Theorem index and source lines](GENERATION.md) · [Previous milestone](HEAT_GUIDE.md)
