# Real roots and reflectionless wells

This guide records the status at milestone 17. [Milestone 18](FREDHOLM_GUIDE.md) derives the logarithmic derivative and the invertibility criterion from the intrinsic determinant.

[Chapter 19, the net count, part 3](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L150-L154) specializes the relative heat trace to real roots and poles in the normalized interval $[-1,1]$. [`Toda.Well.part_three`](TodaWell/Result.lean) constructs the semigroups, gives the trace as a signed sum of scalar well traces, and proves spectral nonnegativity with the determinant hypotheses below. The [chapter proof](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L184-L190) is unchanged between the two linked book snapshots.

### Real-root formula

Let $\mu$ index the distinct positive masses and $X_\mu$ be the reduced product of the transmission factors at mass $\mu$. Use momentum $k$ and the normalized variable $z=ik/\mu$. [`Family`](TodaWell/Roots.lean) specifies finitely many rational channels at a mass, a permutation implementing reciprocity, and the root and pole bounds for each channel. [`normalized_interval`](TodaWell/RootsScale.lean) proves that the momentum condition is equivalent to the book's interval condition. Taking orders after cancellation proves X3 for nonzero real momenta. Reciprocity removes the remaining threshold singularity of the product, even if individual factors are singular there.

The normalized product has the form
$$
X_\mu(z)=\varepsilon_\mu\prod_{0<w\le1}
\left(\frac{z-w}{z+w}\right)^{o_{\mu,w}},\qquad \varepsilon_\mu=\pm1 .
$$
[`normalized_product` and `normalized_order`](TodaWell/RootsScale.lean) give the factorization and identify the integers with meromorphic orders. [`opposite`](TodaWell/Widths.lean) gives $o_{\mu,-w}=-o_{\mu,w}$. The order at zero vanishes. [`width_mem`](TodaWell/Widths.lean) restricts the sum to the finite set of positive widths with nonzero order.

For every $t>0$, [`error_function`](TodaWell/Trace.lean) gives a trace-class difference with
$$
\operatorname{Tr}(U(t)-V(t))=
\sum_\mu\sum_{0<w\le1}o_{\mu,w}
e^{-t\mu^2(1-w^2)}\operatorname{erf}(\mu w\sqrt{t}).
$$
[`real_pair`](TodaWell/Erf.lean) uses the [Gaussian integral](TodaHeat/Phase.lean) to combine the discrete and continuum terms from [milestone 16](CHANNEL_GUIDE.md). A pole contributes with negative multiplicity. The endpoint $w=1$ gives a zero-energy contribution.

### One reflectionless well

[`poschl_teller`](TodaWell/Heat.lean) is a standalone theorem for $a>0$ and real $M$. On complex $L^2(\mathbb R)$ it constructs the two heat semigroups with generators $-H$ and $-H_0$, where
$$
H=-\partial_x^2+M^2-2a^2\operatorname{sech}^2(ax),\qquad H_0=-\partial_x^2+M^2.
$$
It proves trace class and
$$
\operatorname{Tr}(e^{-tH}-e^{-tH_0})=
e^{-t(M^2-a^2)}\operatorname{erf}(a\sqrt t).
$$
This theorem requires no determinant or scattering hypotheses. Substituting $M=\mu$ and $a=\mu w$ yields the well in the book.

* [`reflectionless`](TodaWell/Waves.lean) solves the wave equation for every real momentum, with incident amplitude one and transmitted amplitude $(ik-a)/(ik+a)$. The [bound mode](TodaWell/WavesBound.lean) is $\operatorname{sech}(ax)$ at energy $M^2-a^2$, with squared norm $2/a$. The [integrated change of scattering density](TodaWell/WavesDensity.lean) is $-2a/(k^2+a^2)$.
* The operator proof specializes the cyclic solution to $h=2$, species one, mass parameter $a/2$ and shift $i\pi/2$. [`kink_regular` and `weight_sum`](TodaWell/Kink.lean) check the two tau functions and recover the well potential. The map $(f,-f)\mapsto f$ gives a [continuous linear equivalence](TodaWell/Scalar.lean) and identifies the weak $H^2$ generator graphs in both directions.
* [`kink_trace`](TodaWell/Action.lean) transports the earlier cyclic trace to the scalar Hilbert space. [`translate_flow`](TodaWell/Translate.lean) shifts the two generators by the common energy offset, preserving the exact domain. The [Hilbert trace](TodaSchatten/Trace.lean) includes summability of singular values and a diagonal sum in every Hilbert basis. [`as_wells`](TodaWell/Heat.lean) identifies the signed sum of these actual traces with the error-function sum.

### Operator hypotheses and spectrum

The [combined theorem](TodaWell/Result.lean) starts from a nonnegative self-adjoint vacuum $P$ on a separable complex Hilbert space, a bounded perturbation $JL$ through an auxiliary Hilbert space and a mass-level factorization of a scalar function $d$ on the physical sheet. As in [milestone 16](CHANNEL_GUIDE.md), the factorization is needed where the reduced factors are finite and nonzero. The Lean generators are $A=-(P+JL)$ and $B=-P$. The chapter's perturbed operator is $-A$.

The two conclusions have separate inputs.

| Conclusion | Additional input |
|---|---|
| Error-function formula and signed sum of scalar well traces | A trace-class resolvent difference at one point outside the half-strip and the [logarithmic derivative identity](TodaChannel/Net.lean) $\operatorname{Tr}(R_0-R)=d'/d$ on the physical sheet at common resolvent points with $d\ne0$. |
| $\sigma(P+JL)\subset[0,\infty)$ | [`EigenProduct`](TodaWell/SpectrumProduct.lean) for $K(\lambda)=L R_0(\lambda)J$ on the physical sheet in the vacuum resolvent set. It requires trace class and a convergent product for $d$ of factors $1+q_i$ whose list covers every nonzero eigenvalue of $K$. Only coverage is needed to detect the eigenvalue $-1$. |

[`determinant_nonzero`](TodaWell/Spectrum.lean) excludes zeros of $d$ outside the nonnegative real axis. [`product_unit`](TodaWell/SpectrumProduct.lean) uses the Fredholm alternative and [`konno_inverse`](TodaWell/SpectrumBirman.lean) constructs the bounded inverse. The spectral argument allows non-self-adjoint perturbations. With local analyticity of $d$ and the vacuum resolvent at a physical-sheet spectral point, [`spectral_support`](TodaWell/SpectrumSupport.lean) also finds a mass and a positive-order root $0<w\le1$ with energy $\mu^2(1-w^2)$.

An application to a new model must establish the operator and determinant inputs. This milestone does not construct the general Fredholm determinant or derive its logarithmic derivative from its eigenvalue product.

### Independent numerical check

[`check_well.py`](../../code/check_well.py) computes the relative trace directly from the eigenvalues of two Dirichlet finite-difference matrices on the same interval. It uses 511, 1,023 and 2,047 interior points. Run `python3 code/check_well.py` from the repository root with NumPy and SciPy. In four examples, including $w=1$, the errors decreased by about a factor of four at each refinement. The largest absolute discrepancy after Richardson extrapolation was below $2\times10^{-8}$. This comparison is separate from the Lean proof.

[Theorem index and source lines](WELL.md) · [Previous milestone](CHANNEL_GUIDE.md)
