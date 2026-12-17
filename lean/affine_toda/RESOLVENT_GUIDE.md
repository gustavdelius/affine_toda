# Regular channels and the isolated spectrum

This guide describes milestone 7. See [milestone 8](CONTINUUM_GUIDE.md) for subsequent proofs of physical completeness and convergence.

This milestone covers [hypothesis R](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L35-L48), the [isolated net count](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L112-L166) and the [Jost–Pais comparison](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L197-L236). See the [index of new theorems](RESOLVENT.md) for the Lean names.

| Entry point | Result |
|---|---|
| [Toda.Regular.all_closed](TodaResolvent/RegularReal.lean) | Simultaneous channel data at a real energy away from physical pole energies |
| [Toda.Pais.mesh_ratio](TodaResolvent/PaisWronskian.lean) | Exact Jost–Pais determinant quotient on a finite mesh |
| [Toda.Pais.jost_pais_charge](TodaResolvent/PaisBasis.lean) | Continuum quotient under quadrature convergence, in the bilinear charge basis |
| [Toda.Riesz.continuation](TodaResolvent/RieszContinuation.lean) | Analytic Fredholm alternative for a compact perturbation of the identity on a Hilbert space |
| [Toda.Isolated.inverse](TodaResolvent/SpectralInverse.lean) | Meromorphic perturbed resolvent on the weak Schrödinger graph |
| [Toda.Riesz.weak_spectral](TodaResolvent/RieszWeak.lean) | Riesz range equals the union of weak generalized nullspaces |
| [Toda.Isolated.net_count](TodaResolvent/Spectral.lean) | Algebraic multiplicity equals the net transmission order under the convergence conditions below |

### Regular cyclic channels

Take $m>0$, a nonzero cyclic soliton species $a$, and a shift $\xi$ for which every single-soliton tau function is nonzero on the real axis. The physical closed species at energy $E$ are $b\ne0$ with $E<m_b^2$. The constant Fourier mode reconstructs to zero. Define $s_b=m_b\cos(\theta_a-\theta_b)$, $p_b=m_b\cos(\theta_a+\theta_b)$ and $k_b(w)=\sqrt{m_b^2-w}$. The incoming wave has factor

$$X_b(w)=\frac{k_b(w)-s_b}{k_b(w)-p_b}.$$

[Clear](TodaResolvent/RegularChannels.lean) excludes $E=m_c^2-p_c^2$ for **any** nonzero species $c$ with $p_c\ge0$. This is a sufficient condition. It includes the endpoint $p_c=0$ in the exclusions. At an ordinary point use $G=\psi/X$. At a zero with $b\ne a$, the exclusion forces the strict bound-state sign test by the complementary pole identity. [Bound and translation](TodaResolvent/RegularBound.lean) also work one channel at a time without the global exclusion.

At a simple zero $z$ the [matched outgoing wave](TodaResolvent/RegularMatch.lean) satisfies $\psi_b(z)=l\,v_c(z)$. The pair is $(c,l)=(b-a,e^{-\xi})$ for a regular nontranslation zero and $(-a,-e^{-2\xi})$ for translation. Use
$$G_b(w)=\frac{\psi_b(w)-l\,v_c(w)}{X_b(w)}.$$
[Divided differences](TodaResolvent/RegularDivide.lean) extend the quotient and the homogeneous equation to $z$. The [differentiated asymptotic](TodaResolvent/AnalyticCenter.lean) fixes the growing coefficient there. The remainder is $l\,v_c$, analytic in right-half-line $L^2$. The incoming family is analytic in left-half-line $L^2$. [Representatives](TodaResolvent/RegularTails.lean) includes the center in both almost-everywhere statements.

[Data](TodaResolvent/RegularFamily.lean) retains both equations, both normalizations and the Taylor regularity. [Channels](TodaResolvent/AnalyticChannels.lean) supplies the corresponding input to the earlier Jordan theory. This verifies R for the stated physical channels. An application of the full weak Jordan basis theorem also needs the incoming dimension bound on the physical subspace. The cyclic reconstruction here uses $h$ redundant coordinates for $h-1$ physical directions.

### From a Green mesh to the Jost ratio

For a finite grid, the matrix entries are
$$K_{ij}=\sum_c P_{ic}\,\frac{e^{-\kappa_c|x_i-x_j|}}{2\kappa_c}\,Q_{cj}.$$
The [Volterra split](TodaResolvent/PaisKernel.lean) leaves a strictly triangular part with determinant one after adding the identity. Equal positions are allowed. The [cut at zero](TodaResolvent/PaisCut.lean) gives the left and right values and derivatives entering the Wronskian. The resulting determinant ratio is exact. [Dual coordinates](TodaResolvent/PaisBasis.lean) preserve the bilinear pairing and account for charge conjugation in both determinants.

The limiting theorem uses convergence of these four arrays and convergence of the scalar determinants to $d$. Two sufficient criteria are provided.

* [Consistency](TodaResolvent/PaisConsistency.lean) derives array convergence from weighted Volterra estimates, vanishing residuals and convergence of the trial moments.
* [Fredholm expansion](TodaResolvent/PaisFredholm.lean) passes to the sum of limiting principal minors by dominated convergence. [The majorant](TodaResolvent/PaisMajorant.lean) gives a summable bound $(\sqrt k)^k M^k/k!$ when a grid with $n$ entries satisfies $n\max_{ij}\sum_c |P_{ic}||Q_{cj}|/|2\kappa_c|\le M$. Convergence at each fixed order is still required. [Analyticity](TodaResolvent/PaisHolomorphic.lean) gives the differentiated sum under locally uniform convergence at each order and a common summable bound.

### From the resolvent to algebraic multiplicity

The convention is $R(w)=(\mathcal A-w)^{-1}$ and $P=-(2\pi i)^{-1}\oint R(w)\,dw$. [Birman–Schwinger](TodaResolvent/RieszBirman.lean) and [the Fredholm alternative](TodaResolvent/RieszFredholm.lean) relate eigenvectors to failure of invertibility on the auxiliary space. [Compactness](TodaResolvent/RieszCompact.lean) supplies a finite-rank correction. [Rank-one updates](TodaResolvent/RieszLocal.lean) then construct a meromorphic inverse. The Hilbert hypothesis enters on the auxiliary space. The physical space may be Banach.

[The weak graph comparison](TodaResolvent/SpectralGraph.lean) assumes that the two bounded factors compose to multiplication by the potential difference. Given an analytic free resolvent, compactness nearby and arbitrarily close points off the eigenvalue set, [inverse](TodaResolvent/SpectralInverse.lean) constructs the perturbed resolvent. The [Riesz proof](TodaResolvent/RieszSpectral.lean) identifies the range by contour integration. The [restricted operator](TodaResolvent/RieszBlock.lean) is nilpotent. [Its nilpotence index](TodaResolvent/RieszOrder.lean) is the pole order.

[Trace.count](TodaResolvent/TraceCount.lean) integrates the logarithmic derivative. The trace of a compact projection equals its rank by [rank-one normalization](TodaResolvent/Trace.lean). [Trace.limitModel](TodaResolvent/TraceLimit.lean) gives a complete space of compact operators with convergent partial traces. Its norm controls the operator norm and the supremum of all partial traces. [Trace.basisModel](TodaResolvent/TraceBasis.lean) uses a countable Hilbert basis in each component. The construction needs only this specified trace. It makes no assertion of basis independence on that entire space.

### Exact scope of the net count

[Isolated.net_count](TodaResolvent/Spectral.lean) concludes that for every sufficiently small positive radius,
$$\operatorname{ran} P=\mathcal R(z),\qquad \dim\mathcal R(z)=\sum_b\operatorname{ord}_z X_b.$$
The right side includes negative orders at poles. Two independently specified limits must agree.

1. Finite matrix perturbation determinants converge locally uniformly to $d$ on an open neighbourhood free of the approximating free spectra. Assume $d$ is nonzero on a punctured neighbourhood. The embedded resolvent differences converge in the chosen trace model to a continuous lift of $R_0-R$ there. The [finite determinant computation](TodaResolvent/RieszFinite.lean) and [limit](TodaResolvent/RieszConvergence.lean) give $d'/d=\operatorname{tr}(R_0-R)$.
2. At nearby nonreal parameters, Green meshes converge to the same $d$ and to the charge-normalized Jost data at the cut. The exponential ends, Hirota data, Jost frame and meromorphic transmission factors are inputs. The theorem derives the determinant product as a germ.

The remaining continuum work is to establish the analytic estimates and both convergences for the book's specific operators, and to identify the common limit with the operator Fredholm determinant. Neither a local determinant reduction nor the Jost–Pais equality is an input to this version. No conclusion about the embedded heat trace follows from the isolated contour argument.
