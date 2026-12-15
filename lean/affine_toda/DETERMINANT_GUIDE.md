# The cyclic Fredholm determinant

This guide records the status at milestone 10. [Milestone 11](SHEET_GUIDE.md) identifies the physical spectrum and Riesz projections.

[Part 2 of the Hirota factorization theorem](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L210-L236) holds for every regular cyclic $a_n^{(1)}$ one-soliton. The result is the [Fredholm determinant identity](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L114-L126) on the whole open physical sheet, including its value at removable singularities.

Take $h=n+1$, $m>0$, any nonzero species $a$ modulo $h$, and a complex shift $\xi$ for which no single-soliton tau function vanishes on the real line. Put $\theta_b=\pi b/h$, $m_b=2m\sin\theta_b$ and $k_b(z)=\sqrt{m_b^2-z}$ on the principal branch. For $z\in\mathbb C\setminus[m_1^2,\infty)$ the result is
$$
\det(I+Q(z))=\prod_{b=1}^{h-1}
  \frac{k_b(z)-m_b\cos(\theta_a-\theta_b)}
       {k_b(z)-m_b\cos(\theta_a+\theta_b)}.
$$

The [main operator theorems](TodaDet/Result.lean) are `Toda.Det.fredholm` wherever all denominators are nonzero and `Toda.Det.continued` at **every** sheet point. The latter gives the limit as $w\to z$, $w\ne z$. This matters because Lean assigns a value to division by zero. A direct substitution in the individual factors could lose a cancellation. [Det.germ, Det.cleared and Det.value](TodaDet/Identity.lean) give equality on a punctured neighbourhood, equality after clearing denominators, and the limiting value respectively. The [sheet characterization](TodaNet/EdgeSheet.lean) identifies the intersection of channel domains with the stated cut plane.

### Which determinant?

The [cyclic kernel](TodaContinuum/Limit.lean) acts on the auxiliary $L^2$ space with measure $e^{-m_a|x|}\,dx$ times counting measure on $h$ sites. Write $F$ and $S$ for the [two matrix factors](TodaContinuum/Matrix.lean). The perturbation in the nonconstant Fourier channels equals $e^{-m_a|x|}F(x)S(x)$. The kernel in this measure is
$$
K_z((x,i),(y,j))=\sum_{b\ne 0} S_{ib}(x)
 \frac{e^{-k_b(z)|x-y|}}{2k_b(z)} F_{bj}(y).
$$
The [integral operator](TodaContinuum/MinorOperator.lean) with this kernel is $Q(z)$. To compare conventions, put $\rho(x)=e^{-m_a|x|}$. Multiplication by $\sqrt\rho$ takes the weighted space isometrically onto the unweighted space. In the latter convention the kernel acquires factors $\sqrt{\rho(x)}$ and $\sqrt{\rho(y)}$ at its ends, corresponding to $V_1=\sqrt\rho F$ and $V_2=\sqrt\rho S$. This comparison explains the choice of measure. The Lean theorems work directly with the displayed weighted kernel.

Three descriptions give the same value.

1. The [Fredholm series](TodaContinuum/Series.lean) integrates determinants of sampled kernels and divides each term by the factorial of its order. [Milestone 8](CONTINUUM_GUIDE.md) established analyticity and locally uniform convergence of the quadratures.
2. The [trace-class construction](TodaDet/Operator.lean) expresses $Q=\sum_i u_i\langle v_i,\cdot\rangle$ in operator norm with $\sum_i\|u_i\|\|v_i\|<\infty$. It uses a [Hilbert space representation of the Green kernel](TodaDet/OdeFeatureRealize.lean). The finite determinants of $I+(\langle v_i,u_j\rangle)_{ij}$ tend to the series.
3. [Det.detOneAdd](TodaDet/Intrinsic.lean) is defined from the operator alone by finite orthonormal basis compressions. [Det.basis_limit and Det.series](TodaDet/Result.lean) prove that every basis gives the same limit as the Fredholm series. The proof [normalizes the vectors](TodaDet/Normalize.lean), puts the summable weights $\|u_i\|\|v_i\|$ on the index set, and [compares both finite determinants](TodaDet/Canonical.lean) by dominated convergence. In particular two nuclear expansions with convergent finite determinants cannot give different answers.

### Why the finite product appears

First work at $z=-t$ for sufficiently large real $t$. All rates then lie within $m_a/4$ of $R=\sqrt t$. Split the exponential weight between the measure and the two kernel variables. Opposite factors $e^{-Rx}$ and $e^{Ry}$ cancel in each sampled determinant. This [change of measure](TodaDet/SplitGauge.lean) makes it possible to keep the separated terms bounded on the entire line.

Subtract the free growing exponential in each channel. The [remaining kernel](TodaDet/Kernel.lean) $L(x,y)$ vanishes for $x\le y$. The removed part is a finite product $P B$ through the channel space. For the scaled incoming waves $Y$, the [transformed differential equation](TodaDet/ProfileOde.lean) and [two end limits](TodaDet/ProfileLimits.lean) imply
$$
 Y+LY=P,\qquad I+BY=\operatorname{diag}(X_{ab}).
$$
The [scalar integration argument](TodaDet/OdeFormula.lean) supplies both equations. [Columns](TodaDet/Columns.lean) and [Factor](TodaDet/Factor.lean) assemble them.

The [finite calculation](TodaDet/SplitFinite.lean) uses the quadrature version of $L+(Y+LY)B$. In particular the inner occurrence of $LY$ is also discretized. With the quadrature weights included in $L_N$ and $B_N$,
$$
I+L_N+(I+L_N)Y_N B_N=(I+L_N)(I+Y_N B_N).
$$
The triangular factor has determinant one. Sylvester's determinant identity reduces the second determinant to $\det(I+B_NY_N)$. The [whole-line splitting theorem](TodaDet/SplitResult.lean) passes this calculation to the limit. Thus the identity holds for all sufficiently negative energies. [Analytic continuation](TodaDet/ProfileContinue.lean) of the denominator-cleared identity on the connected physical sheet finishes the proof. This route uses the explicit cyclic solutions and does not assume a matrix Jost–Pais formula.

### Consequences and scope

[Det.order and Det.vanish](TodaDet/Identity.lean) combine the identity with the [independent net count](NET_GUIDE.md). The analytic zero order equals the physical algebraic multiplicity. The determinant vanishes exactly at the physical eigenvalues on the sheet. For $a_4^{(1)}$, $a=1$, the zero and pole at $5m^2/4$ cancel and the determinant is nonzero. [Det.sector](TodaDet/Result.lean) shows that changing the regular complex shift preserves the value, including at cancellations.

The operator proof uses finite compressions of the stated kernel. A general spectral product theorem equating these limits with the infinite product over the eigenvalues of a nonnormal compact operator is outside this development. The work treats the open physical sheet of the cyclic family. It leaves the other families, the boundary values on the continuum cut and the heat trace open.

See the [milestone 10 theorem index](DETERMINANT.md) for the full list of declarations.
