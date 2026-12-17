# The relative heat trace of a cyclic soliton

This guide records the status at milestone 12. [Milestone 13](GENERATION_GUIDE.md) constructs the heat semigroups used below.

[The main theorems](TodaHeat/Result.lean) concern [the relative heat trace in chapter 19](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L144-L153) for a regular cyclic $a_n^{(1)}$ one-soliton. The proof works for every $h=n+1$ with a nonzero species $a\in\mathbb Z/h$, a mass scale $m>0$ and a complex shift $\xi$ for which all the one-soliton tau functions are nonzero on the real line. The physical space is the zero-sum subspace of $h$ copies of $L^2(\mathbb R;\mathbb C)$.

**Scope.** [Heat.resolvent_trace](TodaHeat/Result.lean) proves existence and the relative trace of both inverses at every negative energy, directly from the soliton hypotheses. [Heat.cyclic, Heat.continuum and Heat.error_function](TodaHeat/Result.lean) apply to any two heat semigroups with the specified generators. They prove trace class and evaluate the trace. They leave the construction of those semigroups open. The exact [Evolution](TodaHeat/Evolution.lean) hypotheses are the semigroup law, identity at zero, strong continuity on $[0,\infty)$, operator-norm continuity for $t>0$ and equality of the generator graph with the negative weak Schrödinger graph. Neither a trace estimate nor a determinant identity is an input to the heat theorems.

### The two formulas

Write $U(t)=e^{-t\mathcal A}$ for the soliton semigroup and $V(t)=e^{-t\mathcal A_0}$ for the vacuum. For a nonzero channel $b$, set $M_b=2m\sin(\pi b/h)$ and $\kappa_b=M_b\cos(\pi(a-b)/h)$ using the standard representatives. The simplest evaluation is

$$
\operatorname{Tr}(U(t)-V(t)) =
\sum_{b\ne0} e^{-t(M_b^2-\kappa_b^2)}
   \operatorname{erf}(\kappa_b\sqrt t),\qquad t>0.
$$

The signed argument carries the pole contributions. For each distinct mass $M$, [charge conjugation](TodaHeat/PhaseLevel.lean) gives the product $X_M(k)=\prod_{M_b=M}(ik-\kappa_b)/(ik+\kappa_b)$. Let $o_{M,w}$ be its meromorphic order at $k=-iMw$. Then the contribution of this level is

$$
\sum_{0<w\le1} o_{M,w}e^{-t M^2(1-w^2)}
+\frac{1}{\pi i}\int_0^\infty e^{-t(M^2+k^2)}\partial_k\log X_M(k)\,dk
=
\sum_{0<w\le1} o_{M,w}e^{-t M^2(1-w^2)}
   \operatorname{erf}(Mw\sqrt t).
$$

Both sums use the finite set of nonzero orders. [Phase.normalized_real_order and Phase.normalized_widths](TodaHeat/PhaseNormalized.lean) identify the exact set and the orders in the coordinate $w=ik/M$. Opposite orders cancel within a mass level. [The order at the origin](TodaHeat/PhaseOrder.lean) is zero with a nonvanishing analytic representative there. The calculation retains roots at energies in other channels' continua. It does not classify such energies as embedded eigenvalues.

[Phase.signed](TodaHeat/PhaseSigned.lean) evaluates the continuum integral including the zero-width case. [Heat.positive and Heat.limit](TodaHeat/Result.lean) give strict positivity and the large-time limit one. [Examples](TodaHeat/GaussExamples.lean) include the sine-Gordon kink $\operatorname{erf}(2m\sqrt t)$ and $h=4$, $a=m=1$, with $(1+e^{-2t})\operatorname{erf}(\sqrt{2t})$.

### How the physical trace enters

1. For $s>0$, put $d(z)=\det(I+Q(z))$. [The sampled Jacobi traces](TodaHeat/Jacobi.lean) split into a diagonal and a double sum. [Dominated convergence](TodaHeat/JacobiLimit.lean) turns these into integrals involving the kernel derivative and the first Fredholm minor. The [Green convolution](TodaHeat/GaussGreen.lean) computes that derivative as the pairing of a [physical column and dual row](TodaHeat/Waves.lean).
2. [Synthesis](TodaHeat/Synthesis.lean) and [the correction formula](TodaHeat/Correction.lean) identify these same integrals in the physical resolvent difference. [Heat.relative](TodaHeat/Resolvent.lean) therefore gives $\operatorname{Tr}((\mathcal A+s)^{-1}-(\mathcal A_0+s)^{-1})=-d'(-s)/d(-s)$. [The determinant product](TodaHeat/Derivative.lean) evaluates this scalar. [Heat.inverse and Heat.formula](TodaHeat/Formula.lean) prove that the signed error-function sum is its unique continuous inverse Laplace transform on positive times, under eventual absolute Laplace integrability.
3. [The semigroup generator](TodaHeat/LaplaceGenerator.lean) identifies the operator-valued Laplace integral with the physical inverse. [Schur bounds](TodaHeat/GaussVertical.lean) and [bounded perturbation](TodaHeat/PhaseVertical.lean) control both inverses along one vertical line. Fourier transformation of $t^2 e^{-ct}(U(t)-V(t))$ on positive times gives [twice the difference of cubes](TodaHeat/GaussFourier.lean). Two extra resolvent factors give an [integrable bound independent of the partial trace](TodaHeat/PhaseCubic.lean).
4. [Fourier inversion](TodaHeat/LaplaceFourier.lean) proves convergence of the partial traces for every $t>0$. [Two forward differences](TodaHeat/LaplaceShift.lean) insert $(1-e^{-t})^2$ to control the origin. [Laplace uniqueness](TodaHeat/LaplaceIdentify.lean) then identifies the limit with the explicit function. This route avoids a deformation through channel thresholds.

### Meaning of trace class

[HasTrace](TodaHeat/Result.lean) combines two assertions. The finite-rank trace pairing $F\mapsto\operatorname{tr}(AF)$ is uniformly bounded on $\|F\|\le1$, as specified in [TraceClass](TodaHeat/PhaseClass.lean). Also, every [PartialTrace](TodaHeat/LaplaceTraceBase.lean) gives the same limit. These observations are continuous linear functionals with the prescribed rank-one formula for a uniformly bounded sequence of operators converging strongly to the identity. The [concrete construction](TodaHeat/LaplaceTracePlane.lean) uses finite Hilbert basis expansions componentwise, with [finite-rank idempotent cutoffs](TodaHeat/LaplaceTraceFinite.lean). The project uses the finite-rank dual criterion throughout. [Milestone 14](SCHATTEN_GUIDE.md#two-characterizations-of-trace-class) proves equivalence with summability of singular values in the Hilbert norm.

[Theorem index and source lines](HEAT.md) · [Previous milestone](SHEET_GUIDE.md)
