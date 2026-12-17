# Sectorial operators and the heat contour

This guide records the status at milestone 15. [Milestone 16](CHANNEL_GUIDE.md) evaluates the contour for rational mass levels.

This milestone formalizes the sectorial and contour arguments in [the proof of the net count, part 2, steps 1–3](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L167-L173). It works for general bounded perturbations of a nonnegative self-adjoint operator. [Milestones 12–14](SCHATTEN_GUIDE.md) already gave a separate derivation and explicit evaluation of the cyclic one-soliton trace.

### Main statements

Let $P$ be a self-adjoint partial linear operator on a complex Hilbert space with $\operatorname{Re}\langle x,Px\rangle\ge\mu\|x\|^2$ on its domain ([`Floor P μ`](TodaSector/Vacuum.lean)) and $\mu\ge0$. Let $D$ be a bounded complex-linear map with $\|D\|\le v$. In the chapter $\mu=m_1^2$. Write $\mathcal A=P+D$ on the domain of $P$, and $\mathcal A_0=P$.

* [Sector.bounded_perturbation](TodaSector/Perturbation.lean) gives a strongly continuous heat semigroup with generator $-\mathcal A$, sectoriality and the operator formula below. The perturbation can be non-self-adjoint.
* [Sector.relative_perturbation](TodaSector/Perturbation.lean) treats both semigroups on a separable complex Hilbert space. It gives trace class and the contour formula for their difference if the resolvents differ by a trace-class operator at one point outside the common half-strip.
* [Sector.determinant_heat](TodaSector/Result.lean) replaces the trace of the resolvent difference by the logarithmic derivative of a scalar function $d$ when the two agree on the contour. This identity is an explicit input. The theorem does not assume a heat-trace formula.

### Sign and orientation

Lean's `A` is the generator $-\mathcal A$. The [resolvent definition](TodaSector/Inverse.lean) is `R A z = A.resolvent (-z)`, which is $(\mathcal A-z)^{-1}$. Let $S=\{z:\operatorname{Re}z\ge\mu-v,\;|\operatorname{Im}z|\le v\}$. The [sectoriality result](TodaSector/Maximal.lean) includes a dense domain, closed graph, numerical range in $S$, resolvent existence outside $S$ and
$$
 \|R(z)\| \le 1/\operatorname{dist}(z,S)\qquad (z\notin S).
$$
The sector has vertex $\mu-2v-1$ and semi-angle $\pi/4$. The [three edges](TodaSector/Base.lean) of $\Gamma$ run right at height $-c$, left at height $c$ and down at real part $a$, with $a<\mu-v$ and $c>v$. For each $t>0$, [Sector.heat_formula and Sector.deform_heat](TodaSector/Formula.lean) give the same operator for every such choice,
$$
 e^{-t\mathcal A}=-\frac{1}{2\pi i}\int_\Gamma e^{-tz}R(z)\,dz.
$$
For $R_0(z)=(\mathcal A_0-z)^{-1}$, the order of the resolvents reverses in the relative formula,
$$
 \operatorname{Tr}(e^{-t\mathcal A}-e^{-t\mathcal A_0})
 =\frac{1}{2\pi i}\int_\Gamma e^{-tz}\operatorname{Tr}(R_0(z)-R(z))\,dz.
$$
The [Hilbert trace](TodaSchatten/Trace.lean) includes summability of singular values and the diagonal formula in every Hilbert basis.

### Proof strategy

1. [The self-adjoint vacuum](TodaSector/Vacuum.lean) has a sharp inverse bound $1/s$ for $P+s$ at every $s>0$. [Bounded perturbation](TodaSector/FourierPerturb.lean) uses Tau Ceti's semigroup theory through milestone 13. The [Laplace integral](TodaSector/Inverse.lean) supplies initial resolvent points. The [numerical range](TodaSector/RectNumerical.lean) controls the shifted operator from below. [Finite Neumann steps](TodaSector/Strip.lean) continue invertibility horizontally to every point outside $S$.
2. The Fourier transform of the first time moment yields a [vertical integral of the squared resolvent](TodaSector/Vertical.lean). The extra factor makes the integral absolutely convergent. [Rectangular deformation](TodaSector/Rect.lean) and [edge bounds](TodaSector/Edges.lean) bring it to $\Gamma$. The derivative of $e^{-tz}R(z)$ equals $e^{-tz}(R(z)^2-tR(z))$. [Integration by parts](TodaSector/PrimitiveLinear.lean) removes the extra factor.
3. The [resolvent identity](TodaSector/RectComparison.lean) transports a trace-class difference at $w$ to every common resolvent point. If both resolvent norms on the contour are bounded by $M$, then
$$
 \|R_0(z)-R(z)\|_1\le (1+M|z-w|)^2\|R_0(w)-R(w)\|_1.
$$
The exponential makes this [polynomial bound integrable](TodaSector/FourierPolynomial.lean). [Finite-rank testing](TodaSector/FourierIntegral.lean) proves trace class of the operator-norm integral. [Dominated convergence for the diagonal sums](TodaSector/RectIntegral.lean) identifies its trace. This proof uses an integrable trace-norm bound and does not require a separate construction of a Bochner integral in the trace-class norm.

### Scope

The abstract result starts from a self-adjoint vacuum and a bounded perturbation. Applying it to a new field theory still requires checking those hypotheses and trace class of one relative resolvent. In step 2 the proof gives contour independence. Choosing the contour to enclose the images of particular channel zeros and poles remains part of the channel analysis. In step 3 the one-point trace-class hypothesis replaces the chapter’s Hilbert–Schmidt estimates for the potential. The contour evaluation by general channel factorization, sheet change and residues in steps 4–7 remains separate. This milestone does not claim a proof of the full net count under X1–X3.

[Theorem index and source lines](SECTOR.md) · [Previous milestone](SCHATTEN_GUIDE.md)
