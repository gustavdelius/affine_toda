# General algebraic multiplicity

This guide records the status at milestone 19. [Milestone 20](README.md) proves the eigenvalue product and trace formulas.

[Chapter 19, the net count, part 1](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L115-L164) relates the signed orders of the transmission factors to the algebraic multiplicity of an isolated eigenvalue. [`Toda.Mult.slit_multiplicity` and `Toda.Mult.chapter_count`](TodaMultiplicity/Result.lean) give the two steps of this identity. The [theorem index](MULTIPLICITY.md) includes a short list of Lean commands for inspecting their statements.

For a self-adjoint free operator $P=\mathcal A_0$ with lower bound $m^2$, put $T=P+JL$ on the domain of $P$. The bounded maps $J=V_1$ and $L=V_2$ act between two separable complex Hilbert spaces. No symmetry of $JL$ is required. Define

$$
R_0(z)=(P-z)^{-1},\quad R(z)=(T-z)^{-1},\quad
d(z)=\det(I+L R_0(z)J).
$$

The [one-point hypotheses](TodaFredholm/Local.lean) are that some $w$ is in the resolvent set of $P$, $L R_0(w)J$ is trace class, and $L R_0(w)$ and $R_0(w)J$ are Hilbert–Schmidt. For **every** $z$ outside $[m^2,\infty)$, the theorem proves

$$
\operatorname{ord}_z d =
\operatorname{rank} P_z =
\dim\bigcup_{n\ge0}\ker (T-z)^n =
m_{\rm alg}(z),
\qquad
P_z=-\frac{1}{2\pi i}\oint R(x)\,dx .
$$

The equality holds for every sufficiently small positively oriented circle centred at $z$. The root space is proved finite dimensional. At a regular point the count is zero. [`isolated_slit`](TodaMultiplicity/Isolation.lean) derives isolation by exhibiting a common regular point sufficiently far to the left, then using analyticity and connectedness of the slit plane.

Given finitely many meromorphic germs $X_i$ at $z$ whose product agrees with $d$ on a punctured neighbourhood, the second theorem gives

$$
m_{\rm alg}(z)=\sum_i\operatorname{ord}_z X_i .
$$

Individual factors may have poles there. The proof permits cancellation across factors. Rationality, reciprocity and bounds on roots play no role in `chapter_count`. The [rational-channel specialization](TodaMultiplicity/Sheet.lean) uses the earlier definition of factorization and computes the orders in momentum $k_i=-i\sqrt{m_i^2-z}$, after grouping channels at the same mass.

### How the proof works

1. [`meromorphic`](TodaMultiplicity/Mero.lean) combines the compact analytic Fredholm alternative with the actual inverse of the shifted generator. The [abstract theorem](TodaMultiplicity/Net.lean) needs only a free regular point with perturbed regular values arbitrarily close, plus the one-point ideal hypotheses and the two graph realizations. Self-adjointness is used for the full slit-plane application.
2. [`local_bound`](TodaMultiplicity/Bound.lean) propagates a trace-norm bound near each common regular point. Compactness gives a uniform bound on each sufficiently small circle. The bound may grow as the circle shrinks.
3. [`circle_trace` and `residue`](TodaMultiplicity/Circle.lean) pass the Hilbert trace through the circle integral using that bound. The analytic free resolvent integrates to zero. The [logarithmic derivative](TodaFredholm/Perturbation.lean) is $\operatorname{Tr}(R_0-R)$, so its residue gives the trace of the projection with the minus sign above.
4. [`projection_rank`](TodaMultiplicity/Rank.lean) computes the trace of a compact trace-class idempotent by a finite basis of its range. Orthogonality of the projection is unnecessary. [`projection_count`](TodaMultiplicity/Projection.lean) combines this calculation with the Riesz contour theorem.
5. [`mem_kerPower` and `mem_rootSpace`](TodaMultiplicity/RankPower.lean) identify the root space with the increasing union of power kernels on Tau Ceti’s iterated domains. The [range and trace identities](TodaMultiplicity/Multiplicity.lean) hold for all sufficiently small radii. In the generator notation of the earlier milestones, $A=-T$ and $B=-P$. Thus `rootSpace A z` equals `roots T z`, and `R A z` is the physical resolvent.

### Poles and Jordan chains

[`spectral_chain`](TodaMultiplicity/Result.lean) gives an actual chain in the operator domain at every spectral point in the slit plane. [`longest_chain`](TodaMultiplicity/Jordan.lean) identifies its maximum length $k+1$ with the pole order of $R$. The power kernel reaches the full root space at $k+1$ and is still smaller at $k$. This length is bounded by $m_{\rm alg}$, which counts all chains together. A simple determinant zero gives a one-dimensional root space and a simple resolvent pole.

### Scalar coupling

For any trace-class operator $K$ on a separable complex Hilbert space and any $\mu\ne0$, [`eigenvalue_order`](TodaMultiplicity/Coupling.lean) gives

$$
\operatorname{ord}_{t=-1/\mu}\det(I+tK)
=\dim\operatorname{maxGenEigenspace}(K,\mu).
$$

The right side is mathlib’s maximal generalized eigenspace. The proof uses the [inverse relation](TodaMultiplicity/CircleCoupling.lean) of $-K$ so it applies even when $K$ has a kernel. [`coupling_trace`](TodaMultiplicity/Jacobi.lean) supplies the logarithmic derivative, and [`coupling_root`](TodaMultiplicity/RankCoupling.lean) identifies the generalized eigenvectors. No normality assumption is used.

### Scope

The perturbation formula is local to the free resolvent set. It does not count eigenvalues embedded in the free continuum or at a threshold. The [cyclic proof](NET_GUIDE.md) and [cyclic determinant identity](DETERMINANT_GUIDE.md) remain separate. For a new model, one must still establish the one-point ideal estimates and the transmission factorization. The coupling result determines the zeros with their multiplicities. [Milestone 20](README.md) establishes convergence and rules out a nonconstant zero-free factor.
