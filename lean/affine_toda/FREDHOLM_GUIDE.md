# General Fredholm determinants

This guide records the status at milestone 18. [Milestone 19](MULTIPLICITY_GUIDE.md) identifies determinant order with algebraic multiplicity and Riesz rank. [Milestone 20](README.md) proves the general eigenvalue product and Lidskii’s formula.

[Chapter 19, the net count](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L115-L164) uses a Fredholm determinant to relate scattering data to the spectrum and the relative heat trace. [`Toda.Fred.net_theorem`](TodaFredholm/Result.lean) constructs both heat semigroups and proves the two heat formulas with the actual determinant. It also gives spectral nonnegativity in the real-root case. The [theorem index](FREDHOLM.md) links the proofs and lists the audited declarations.

### What the determinant requires

Let $E$ be the physical space and $F$ the auxiliary space. The application uses separable complex Hilbert spaces. Write $P=\mathcal A_0$, $J=V_1:F\to E$, $L=V_2:E\to F$ and $\mathcal A=P+JL$. The Lean generators are $B=-P$ and $A=-\mathcal A$, so `R B z` means $R_0(z)=(P-z)^{-1}$. Define

$$
Q(z)=L R_0(z)J,\qquad d(z)=\det(I+Q(z)).
$$

[`Ideals B L J w`](TodaFredholm/Local.lean) asks for a single $w$ in the free resolvent set where $Q(w)$ is trace class and $LR_0(w)$ and $R_0(w)J$ are Hilbert–Schmidt. The point $w$ may be a perturbed eigenvalue. [`transport`](TodaFredholm/FirstResolvent.lean) propagates all three ideal conditions throughout the free resolvent set. The [local trace-norm bound](TodaFredholm/Local.lean) and operator-norm differentiability give [analyticity](TodaFredholm/Perturbation.lean) of $d$ there, including at zeros.

At every such $z$, $d(z)=0$ is equivalent to the existence of a nonzero eigenvector of $\mathcal A$ with eigenvalue $z$. Nonvanishing is equivalent to invertibility of the shifted operator. At common resolvent points [`resolvent_trace`](TodaFredholm/Perturbation.lean) proves trace class and the identity

$$
\operatorname{Tr}\big(R_0(z)-R(z)\big)=\frac{d'(z)}{d(z)}.
$$

The proof [factors the determinant increment](TodaFredholm/FirstLog.lean) around a regular point. [Hilbert–Schmidt cyclicity](TodaFredholm/Hilbert.lean) identifies the auxiliary trace with the trace of the [Konno–Kuroda resolvent correction](TodaFredholm/HilbertKonno.lean). This discharges the `LogIdentity` and resolvent comparison inputs of [milestone 16](CHANNEL_GUIDE.md), and replaces the `EigenProduct` hypothesis of [milestone 17](WELL_GUIDE.md) for the spectral conclusion.

### Consequences for the net count

The heat application assumes a nonnegative self-adjoint $P$, bounded $J,L$ with a bound on $\|JL\|$, positive masses, the ideal hypotheses above and the channel factorization of $d$. [`Factorizes`](TodaChannel/Mass.lean) compares values on the physical sheet where all level factors are nonzero. The mass-level factors are reduced products of the individual channels. The physical sheet condition is $m_i^2-z$ in the slit plane for every mass.

* At a physical point in the free resolvent set, [`determinant_order`](TodaFredholm/Result.lean) gives the exact sum of signed orders of the rational mass-level factors at $k_i=-i\sqrt{m_i^2-z}$. [`isolated` and `eigen_iff_positive`](TodaFredholm/Zeros.lean) give a punctured neighborhood in the perturbed resolvent set and detect eigenvectors exactly when the sum is positive. These statements allow complex roots.
* With [rational channels, reciprocity and regularity on the nonzero real momentum axis](TodaChannel/Net.lean), `heat_count` gives the relative heat trace as the discrete sum plus the phase integral of part 2.
* With the [real-root hypotheses](TodaWell/Roots.lean), `net_theorem` gives the error-function formula and signed sum of well traces of part 3. The spectrum lies in $[0,\infty)$. [`spectral_support`](TodaFredholm/Result.lean) locates a positive-order level root at every physical spectral point in the free resolvent set.

### General operator results

The definition [`Det.detOneAdd`](TodaDet/Intrinsic.lean) from milestone 10 takes a limit of finite orthonormal compressions. The following results work for arbitrary trace-class operators on separable complex Hilbert spaces, including nonnormal ones.

* [`controlled_expansion` and `section_limit`](TodaFredholm/Atom.lean) bound the mass of a countable rank-one expansion by the sum of singular values and prove convergence to the same determinant in every Hilbert basis.
* [`det_mul`](TodaFredholm/Multiply.lean) proves multiplicativity. The [finite identity](TodaFredholm/Product.lean) inserts the intermediate projection $P_s$ in $A+B+AP_s B$. The [moving compression limit](TodaFredholm/Moving.lean) removes it. [`det_unit`](TodaFredholm/AtomUnit.lean) identifies nonvanishing with invertibility. [`hs_sylvester`](TodaFredholm/HilbertSwap.lean) equates the determinants for $UV$ and $VU$ on different spaces for Hilbert–Schmidt $U,V$.
* [`det_bound`](TodaFredholm/AtomBound.lean) bounds $|\det(I+H)-1-\operatorname{Tr}H|$ by $C\|H\|_1^2$ for $\|H\|_1<1$. [`det_lipschitz` and `det_tendsto`](TodaFredholm/AtomContinuity.lean) give local Lipschitz continuity and convergence in trace norm, even at a singular centre.
* [`analytic_limit`](TodaFredholm/FirstAnalytic.lean) proves analyticity of the determinant for operator-norm holomorphic families with locally bounded trace norm. [Scalar coupling](TodaFredholm/AtomCoupling.lean) gives an entire determinant with discrete exceptional couplings. [`jacobi`](TodaFredholm/AtomJacobi.lean) gives the logarithmic derivative along every trace-class direction at a regular point.

### Remaining mathematical work

The abstract argument does not prove the general eigenvalue product with algebraic multiplicities. It proves the invertibility criterion directly. For the general first part of the net count, the missing step is to identify the order of this determinant with the rank of the Riesz projection. [`Trace.multiplicity`](TodaResolvent/TraceCount.lean) already does this given a meromorphic resolvent and a continuous lift of its difference with the free resolvent into a complete trace model. Applying it here requires those constructions. An alternative is to use [`Sector.trace_integral`](TodaSector/Trace.lean) on a small circle and bound the trace norm of the resolvent difference there. The [cyclic counting proof](NET_GUIDE.md) is separate. For a new fluctuation operator, the ideal estimates and transmission factorization still require proofs in that model. The [cyclic determinant identity](TodaDet/Result.lean) uses the same `detOneAdd` definition. This milestone makes no change to the book or its status labels.
