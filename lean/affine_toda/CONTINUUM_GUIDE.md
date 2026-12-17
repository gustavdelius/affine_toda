# Continuum limits and physical Jordan completeness

This guide records the status at milestone 8. [Milestone 9](NET_GUIDE.md) proves the cyclic net count by a direct construction at poles.

The two questions come from the [Jordan basis theorem](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L37-L65) and the [net count](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L114-L126). The [cyclic example](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L243-L261) tests both. The [theorem index](CONTINUUM.md) gives the Lean names and source lines.

| Question | Result |
|---|---|
| Can redundant cyclic coordinates hide a Jordan chain? | [Modal.physical](TodaContinuum/Jordan.lean) proves equality of the physical and full weak root spaces for every complex parameter. |
| Which modes span the root space? | [Modal.complete](TodaContinuum/Jordan.lean) gives independent incoming waves, their number and semisimplicity at regular real energies. |
| What happens at and below zero? | [Modal.negative and Modal.translation](TodaContinuum/Energy.lean) give a trivial root space below zero and exactly one translation channel at zero. |
| Do the sampled cyclic determinants converge on the whole line? | [CyclicLimit.convergence and CyclicLimit.exists_mesh](TodaContinuum/Limit.lean) give a locally uniform limit and prove analyticity on the physical sheet. |
| What does this series control? | [CyclicLimit.trace_limit](TodaContinuum/Trace.lean) gives the finite Jacobi trace limit. [CyclicLimit.invertible](TodaContinuum/Operator.lean) gives invertibility on the auxiliary space wherever the series is nonzero. |
| When does the series equal the normalized Wronskian? | [Green.compact_frame](TodaContinuum/GreenResult.lean) proves this for a continuous, compactly supported, complex symmetric rank-one perturbation of a diagonal system. |

### Physical Jordan completeness

Take $h=n+1$, $m>0$, a nonzero soliton species $a$ modulo $h$ and a complex shift $\xi$. Assume every single-soliton tau function is nonzero everywhere on the real axis. The physical subspace in the redundant coordinates is
$$H_{\rm phys}=\{u\in L^2(\mathbb R)^h:\ \sum_j u_j=0\}.$$

The [matrix column sums](TodaContinuum/PhysicalPlane.lean) vanish. Summing a weak chain equation therefore gives a scalar constant-coefficient equation. Its homogeneous equation has no nonzero whole-line square-integrable solutions. [Induction along the chain](TodaContinuum/PhysicalRoots.lean) puts every iterate in $H_{\rm phys}$. This works for any complex spectral parameter.

The dimension bound on the incoming solution space needs a separate argument. For real energy $E$, [add $E/h$ to each matrix entry](TodaContinuum/Mode.lean). This preserves the [weak root space](TodaContinuum/PhysicalShift.lean) and places the constant Fourier mode exactly at threshold. The [change of basis](TodaContinuum/Transform.lean) and [tail estimate](TodaContinuum/TransformTail.lean) let the incoming dimension bound count just the nonconstant closed modes. The [incoming solutions](TodaContinuum/Channel.lean) survive this change.

For each nonzero species $c$ put $p_c=m_c\cos(\theta_a+\theta_c)$. At real $E$ the [regularity condition](TodaResolvent/RegularChannels.lean) excludes every $E=m_c^2-p_c^2$ with $p_c\ge0$, including the endpoint $p_c=0$. For the remaining energies Lean proves
$$\mathcal R(E)=\ker(\mathcal A-E),\qquad
\dim\mathcal R(E)=\sum_{\substack{b\ne 0\\E<m_b^2}}\operatorname{ord}_E X_{ab}.$$
Each summand is zero or one. The basis consists of the actual $L^2$ classes of the incoming waves for the contributing channels. This includes embedded energies satisfying the exclusion. All nonpositive energies [satisfy it automatically](TodaContinuum/PhysicalEnergy.lean). Pole cancellations such as the $a_4^{(1)}$ example require a separate argument. This is completeness in each generalized eigenspace, with no assertion about a spectral expansion of arbitrary scattering states.

### From the cyclic meshes to a Fredholm series

[Fourier factorization](TodaContinuum/Matrix.lean) writes the physical perturbation as $e^{-m_a|x|}F(x)G(x)$ with continuous bounded factors. Put the exponential in the measure $\mu$ on $\mathbb R\times\{0,\ldots,h-1\}$, with counting measure on the finite index. Only the nonconstant Fourier channels propagate. With $\kappa_b=\sqrt{m_b^2-z}$ on the common sheet $\operatorname{Re}\kappa_b>0$, the auxiliary kernel is
$$K_z((x,i),(y,j))=\sum_{b\ne0}G_{ib}(x)
\frac{e^{-\kappa_b|x-y|}}{2\kappa_b}F_{bj}(y).$$

The limit is the [series](TodaContinuum/Series.lean)
$$D(z)=\sum_{k\ge0}\frac{1}{k!}\int\det[K_z(t_i,t_j)]_{i,j=1}^k\,d\mu^{\otimes k}(t).$$
A measurable label assigns each point to a sample site, with cell mass as its weight. The selected sites must converge to the point almost everywhere. Lean [constructs such meshes](TodaContinuum/PhysicalMesh.lean). The estimates allow unequal cell weights and unbounded spatial support.

At fixed order the discrete determinant expansion is a product integral. Repeated indices vanish. For a kernel bound $B$ and total mass $M$, [the bound](TodaContinuum/MinorBound.lean) is $k^{k/2}(BM)^k/k!$. [Dominated convergence](TodaContinuum/Converge.lean) gives absolute summability and convergence of the determinants. [Local uniformity](TodaContinuum/MinorLimit.lean) gives [spectral derivative convergence](TodaContinuum/MinorAnalytic.lean). At $D(z)\ne0$, the weighted matrices $A_n=I+K_{z,n}$ satisfy
$$\lim_n\operatorname{tr}(A_n^{-1}A_n')=D'(z)/D(z).$$
Separately, [bordered minors](TodaContinuum/MinorInverse.lean) construct a two-sided bounded inverse for $I+K_z$ on $L^2(\mu)$ when $D(z)\ne0$.

### Jost data and remaining steps

For a finite measure supported on $[-A,A]$, the [Volterra construction](TodaContinuum/GreenExist.lean) uses an exponentially weighted contraction to solve the two column equations. With no atom at the cut and given consistent cut data, [array convergence](TodaContinuum/GreenFinish.lean) and [determinant convergence](TodaContinuum/IntegralPais.lean) yield the Jost–Pais quotient. Now take $\operatorname{diag}(d)+P(x)P(x)^T$ with $P$ continuous and zero outside this interval. The proof uses Lebesgue measure and constructs both normalized frames. It verifies the [differential equations](TodaContinuum/GreenBeamODE.lean) and [normalizations](TodaContinuum/GreenFrame.lean) for $\kappa_i^2=d_i-z$ with positive real parts. The transpose here is bilinear.

The whole-line cyclic determinant result and the compact-support Jost result have different hypotheses. Completing the [isolated net count](RESOLVENT_GUIDE.md) for the cyclic soliton still requires the Jost comparison for its full exponentially decaying matrix potential and a comparison of the logarithmic derivative with the physical resolvent trace. The finite Jacobi trace limit alone gives no trace-norm convergence. Identification of $D$ with the trace-class eigenvalue product and the converse to the invertibility test also remain open.

### How the results fit the isolated count

A direct target for the next proof is [Trace.count](TodaResolvent/TraceCount.lean). Its inputs separate three remaining tasks.

1. Construct the free resolvent in physical Fourier coordinates. Relate the operator on the weighted auxiliary space to the weak graph there. Derive the local meromorphic resolvent and prove nonvanishing of $D$ on a punctured neighbourhood of the isolated level.
2. Lift $R_0-R$ continuously into a [trace model](TodaResolvent/Trace.lean). Show its trace is the limit of the finite Jacobi traces above. The matrices in those traces depend on $z$ through the square roots. The earlier [finite resolvent comparison](TodaResolvent/RieszConvergence.lean) takes affine matrix pencils, so substituting the meshes into that theorem would require another argument.
3. Control both tails of the cyclic Jost columns together with the derivatives at the cut. Match the physical Fourier pairing with the [charge basis](TodaResolvent/PaisBasis.lean) and establish $D=\prod_b X_{ab}$ as a meromorphic germ.

These steps would give the isolated count without first proving an eigenvalue-product formula for every integral operator. The pole-exclusion argument in [Modal.complete](TodaContinuum/Jordan.lean) does not decide multiplicities at coincident zeros and poles.
