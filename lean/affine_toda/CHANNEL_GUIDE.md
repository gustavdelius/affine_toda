# Rational channels and the relative heat trace

This guide records the status at milestone 16. [Milestone 17](WELL_GUIDE.md) evaluates the trace for real roots and proves the well interpretation.

[Chapter 19, the net count, part 2](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L114-L146) expresses a relative heat trace in terms of transmission factors. This milestone evaluates the contour in [steps 4–7](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L174-L180) under X1–X3. It also constructs the common contour required in step 2. The chapter is unchanged between the two linked book snapshots.

### Main result

[`Toda.Channel.net_count`](TodaChannel/Net.lean) proves that the heat difference is trace class and, for every $t>0$,
$$
\operatorname{Tr}(U(t)-V(t)) =
\sum_{\mu}\left[
\sum_{\substack{\operatorname{Im}\zeta<0\\ \operatorname{ord}_\zeta X_\mu\ne0}}
\operatorname{ord}_\zeta X_\mu\,e^{-t(\mu^2+\zeta^2)}
+\frac{1}{\pi i}\int_0^\infty e^{-t(\mu^2+k^2)}
\frac{X_\mu'(k)}{X_\mu(k)}\,dk\right].
$$

Here $U$ and $V$ are the perturbed and vacuum heat semigroups. The [expression for each level](TodaChannel/Orders.lean) identifies its finite support and signed integer orders with `meromorphicOrderAt`. The sum includes every lower-half-plane zero and pole, even if its energy is embedded in the continuum of another level or coincides with another threshold.

[`Toda.Channel.perturbation_count`](TodaChannel/Perturbation.lean) starts from a nonnegative self-adjoint vacuum with a lower form bound and a bounded complex perturbation on a separable complex Hilbert space. It constructs both semigroups via [milestone 15](SECTOR_GUIDE.md) and gives the formula subject to the inputs below.

### Inputs for an application

1. Supply a finite family indexed by mass level. Group all channels of equal mass together. The theorem allows arbitrary real mass parameters since the energy depends only on their squares. [`Channels`](TodaChannel/Net.lean) uses a finite index type at each level and one `RatFunc ℂ` per channel in momentum $k$ (X1). For the book's positive masses, substitute $z_b=ik/m_b$. The conjugation permutation acts within the level. Its reciprocal identity holds off a finite exceptional set (X2). The **reduced level product** has order zero at every real $k\ne0$ (X3).
2. Give a scalar determinant $d$ and [`Factorizes`](TodaChannel/Mass.lean) on the common physical sheet wherever the reduced levels are finite and nonzero. Give [`LogIdentity`](TodaChannel/Net.lean), stating $\operatorname{Tr}(R_0-R)=d'/d$ at common resolvent points on that sheet with $d\ne0$. The theorem proves that the chosen contour meets these conditions.
3. Establish trace class of the relative resolvent at one point. The perturbation theorem uses a point outside the common half-strip. The more general `net_count` accepts any common resolvent point and takes the sectorial realizations and semigroups as inputs.

Proving the determinant identities and trace-class input for a general field theory remains separate. The [cyclic soliton evaluation](HEAT_GUIDE.md) is an earlier independent result. The error-function formula for general levels in part 3 is beyond this milestone.

### Proof and sign conventions

* [Polynomial factorization](TodaChannel/RationalPoly.lean) and [multiplication in the rational function field](TodaChannel/RationalProduct.lean) cancel common factors before evaluation. [Reflection of the orders](TodaChannel/RationalBase.lean) removes the possible singularity at zero momentum. The [logarithmic derivative](TodaChannel/Rational.lean) is a finite signed sum over pairs $\zeta=-ib$ and $-\zeta$, with $\operatorname{Re} b>0$.
* [`momentum_inverse` and `momentum_deriv`](TodaChannel/Momentum.lean) treat $k=-i\sqrt{\mu^2-\lambda}$ on the physical sheet. [`large_frame`](TodaChannel/Mass.lean) puts every energy $\mu^2-b^2$ strictly inside a common contour and leaves all cuts off its boundary. The construction works for any finite set of levels.
* For one pair put $s=\sqrt{\mu^2-\lambda}$. Its [transformed logarithmic derivative](TodaChannel/Transform.lean), before multiplication by the signed order, is
$$
\frac{b}{s(\lambda-\mu^2+b^2)}
=\frac{1}{\lambda-(\mu^2-b^2)}
-\int_0^\infty \frac{2b}{\pi(k^2+b^2)}\,
                 \frac{dk}{\lambda-(\mu^2+k^2)}.
$$
  The proof uses the [complex Stieltjes transform](TodaChannel/Stieltjes.lean), valid also for nonreal $b$ with positive real part. This identity reduces the contour evaluation to [scalar poles](TodaChannel/Residue.lean). [Fubini's theorem](TodaChannel/ResidueFubini.lean) applies by a uniform separation bound and absolute integrability on each edge.
* [`weighted_residue`](TodaChannel/Weighted.lean) checks the signed coefficient directly by a punctured limit. [`full_line_residues`](TodaChannel/HalfLine.lean) gives the chapter's full-line identity and `half_line` proves the factor of two by parity. The proof obtains the same contour evaluation by the transform above. It does not formalize the chapter's geometric deformation of the curved momentum path.
* [`mass_split` and `mass_formula`](TodaChannel/Mass.lean) differentiate the product near the contour and sum the absolutely convergent contributions. [`trace_levels`](TodaChannel/Net.lean) substitutes the result into the operator trace.

### Independent sign check

The optional [quadrature script](../../code/check_orientation.py) differentiates a product of rational functions directly. It compares the three oriented edges in the energy plane with the signed sum and positive-momentum integral. Run `python3 code/check_orientation.py` from the repository root with SciPy installed. The ten checks cover two contours, a complex zero and its reciprocal, repeated zeros and poles, a zero-energy term and complete cancellation. These are numerical checks. The Lean proofs do not use SciPy.

[Theorem index and source lines](CHANNEL.md) · [Previous milestone](SECTOR_GUIDE.md)
