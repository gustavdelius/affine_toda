# Schatten class and the relative heat trace

This guide records the status at milestone 14. [Milestone 15](SECTOR_GUIDE.md) gives the general contour argument.

[The main results](TodaSchatten/Result.lean) express the relative heat trace of [chapter 19](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L144-L153) in the Hilbert space of cyclic one-soliton fluctuations. The [previous construction](GENERATION_GUIDE.md) uses a maximum norm on the zero-sum subspace of $h$ copies of complex $L^2(\mathbb R)$. The [Hilbert model](TodaSchatten/Physical.lean) uses
$$
  \langle x,y\rangle = \sum_{j\in\mathbb Z/h} \langle x_j,y_j\rangle_{L^2}.
$$
The continuous linear equivalence $J$ leaves each component unchanged. The transported operator is $\widehat A=JAJ^{-1}$. [Transport of the heat evolution](TodaSchatten/Evolution.lean) carries the semigroup identities, both continuity statements and the weak generator graph across this equivalence. The equivalence preserves trace-class membership and trace values. Individual singular values depend on the choice of Hilbert norm.

### Two characterizations of trace class

For a bounded operator $A$ on a complex Hilbert space, [Schatten.singular_iff and Schatten.schatten_iff](TodaSchatten/Equivalence.lean) identify three conditions.

* The pairings $\sum_i v_i(Ax_i)$ are uniformly bounded over all finite lists of vectors $x_i$ and continuous linear functionals $v_i$ with $\|\sum_i x_i v_i\|\le1$. This is [Heat.TraceClass](TodaHeat/PhaseClass.lean).
* The sequence of singular values is summable. Tau Ceti defines `singularValue` by the zero-based approximation numbers $s_n(A)=\inf_{\operatorname{rank} R\le n}\|A-R\|$. For compact operators the Schmidt expansion identifies these numbers with the decreasing rearrangement of its positive coefficients, padded with zeros if necessary.
* $A$ belongs to Tau Ceti's Schatten ideal at $p=1$, equivalently its trace-class ideal.

The [compactness argument](TodaSchatten/Compact.lean) tests against finite sections of $A^*$, bounding the sum of squared column norms in a Hilbert basis. The resulting Hilbert–Schmidt estimate gives compactness. In the [Schmidt expansion](TodaSchatten/Forward.lean), finite partial isometries pair left and right singular vectors. They test the sums of singular values directly. For the [converse](TodaSchatten/Reverse.lean), expand each $x_i$ in an orthonormal basis of their finite-dimensional span. The pairing becomes a diagonal sum for the product of the test operator with $A$. Ky Fan's inequality bounds its modulus by the sum of the singular values of $A$.

### Identifying the trace

[The comparison theorem](TodaSchatten/Trace.lean) also identifies the value computed by [the earlier partial traces](HEAT_GUIDE.md#meaning-of-trace-class). For the physical space, [Schatten.physical_trace](TodaSchatten/Model.lean) states
$$
 \text{Heat.HasTrace}(A,l)
 \iff \sum_n s_n(\widehat A)<\infty\quad\text{and}\quad
 \sum_i \langle b_i,\widehat A b_i\rangle=l
 \quad\text{for every Hilbert basis }b.
$$
[Finite orthogonal projections](TodaSchatten/Basis.lean) pulled back through $J$ are admissible observations. All sequences of finite subsets tending to the full basis give the same limit. Separability lets us conclude unconditional convergence. Conversely, a [summable rank-one expansion](TodaSchatten/Series.lean) gives a [common limit](TodaSchatten/Limit.lean) for all admissible observations by dominated convergence. The basis formula identifies that limit. In Lean, `Schatten.trace` sums the diagonal in a chosen Hilbert basis. [HasTrace.absolute and HasTrace.value](TodaSchatten/Trace.lean) prove absolute convergence in every Hilbert basis and identify this value. The comparison of trace values uses separability. The criterion for class membership works on arbitrary complex Hilbert spaces.

### Application to cyclic solitons

Let $h=n+1$, $m>0$, $a\ne0$ in $\mathbb Z/h$ and $\xi\in\mathbb C$ with all single-soliton tau functions nonzero on the real line. Let $U_\xi$ and $V$ be the soliton and vacuum heat semigroups constructed in [milestone 13](TodaGeneration/Existence.lean). Put $D_t=\widehat{U_\xi(t)}-\widehat{V(t)}$. Then for $t>0$,
$$
 D_t\in S_1,\qquad
 \operatorname{Tr} D_t =\sum_{b\ne0}
  e^{-t(M_b^2-\kappa_b^2)}\operatorname{erf}(\kappa_b\sqrt{t}),
 \quad M_b=2m\sin(\pi b/h),\quad
 \kappa_b=M_b\cos(\pi(a-b)/h).
$$
Use the standard representatives of $a,b$. [The final module](TodaSchatten/Result.lean) includes the continuum and grouped error-function formulas, the zero relative trace between two regular shifts and the negative-energy relative resolvent trace. No trace is assigned separately to the vacuum or soliton heat semigroup. The general sectorial contour argument in the chapter remains outside this cyclic application.

[Theorem index and source lines](SCHATTEN.md) · [Previous milestone](GENERATION_GUIDE.md)
