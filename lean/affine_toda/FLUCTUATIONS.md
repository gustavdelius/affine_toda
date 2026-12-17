# Fluctuation spectra and threshold blocks

This records the scope at milestone 6. See [milestone 7](RESOLVENT_GUIDE.md) for the subsequent analytic comparisons.

The target is [chapter 19, from hypothesis H through the folded example](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L197-L309). The [theorem index](THEOREMS.md) locates all 254 public declarations. For the exact hypotheses, use `import TodaFluctuation` followed by `#check` and a theorem name.

| Entry point | Conclusion |
|---|---|
| [Toda.Probe.incident](TodaFluctuation/Incident.lean) | Linearization for any finite static cyclic soliton background with regular interactions and nonvanishing tau functions |
| [Toda.Cyclic.scattering_op](TodaFluctuation/CyclicIncident.lean) | The physical fluctuation equation for complex momentum away from the pole |
| [Toda.Cyclic.bound_iff](TodaFluctuation/CyclicSigns.lean) | Exact sign test for square integrability at the transmission zero |
| [Toda.Cyclic.a4_product](TodaFluctuation/CyclicProduct.lean) | Order zero for the full four-factor product at $5m^2/4$ |
| [Toda.Pair.threshold_block](TodaFluctuation/ThresholdBlock.lean) | Double zero, self-orthogonal eigenfunction and absence of a weak $L^2$ lift |
| [Toda.Jost.factor and Toda.Jost.ratio](TodaFluctuation/JostFactor.lean) | Wronskian matrix and Jost determinant ratio |
| [Toda.Multiplicity.spectral_count](TodaFluctuation/Combine.lean) | Net order equals the dimension of a locally reduced spectral block under the stated analytic comparisons |

### From the Hirota equation to a physical wave

[Probe](TodaFluctuation/Probe.lean) divides the subset sum according to whether the new soliton is present. Write the resulting tau function as $T+rS e^{wt}$. The bilinear equation is quadratic in $r$. Subtracting its values at $r=1$ and $r=-1$ extracts the linear coefficient exactly. [Linearize](TodaFluctuation/Linearize.lean) proves the scalar mode equation for $S/T$ at spectral parameter $-w^2$. [Matrix](TodaFluctuation/Matrix.lean) takes the cyclic backward difference, which sums these coefficients against $\alpha_j=e_j-e_{j+1}$. The physical matrix is complex symmetric. The pairing in this calculation is bilinear.

### Cyclic solitons

For $m>0$ and nonzero $a,b$ in $\mathbb Z/h$, the [one-soliton specialization](TodaFluctuation/CyclicBridge.lean) identifies the interaction with the book's transmission factor. [CyclicRegular](TodaFluctuation/CyclicRegular.lean) gives a regular phase for every rank. [CyclicOrder](TodaFluctuation/CyclicOrder.lean) and [CyclicEnergy](TodaFluctuation/CyclicEnergy.lean) compute orders in the momentum and energy coordinates, including the nonzero derivative condition for changing coordinates.

At a zero with $\kappa>0$ and $b\ne a$, each physical component is in $L^2$ exactly when $\cos\vartheta_b\sin(\vartheta_a-\vartheta_b)>0$. A negative sign gives growth in channel $b-a$ and a pole at the same energy. A zero sign gives a bounded threshold resonance with a nonzero limit. The two conjugate factors have opposite orders at threshold. [Translation](TodaFluctuation/CyclicTranslation.lean) treats $b=a$ separately. [Failure](TodaFluctuation/Failure.lean) excludes the analytic half-line data of hypothesis R for the nondecaying zero modes and for the folded double zero. The positive sign proves square integrability of the mode. Constructing the full analytic families of R in all regular cases remains separate.

The [exact $a_4$ example](TodaFluctuation/CyclicExample.lean) locates the collision below the lightest threshold. The orders at that energy are $-1,+1,0,0$ for $b=1,2,3,4$. Turning this cancellation into an assertion about isolated spectral projections uses the analytic inputs described below.

### Folded threshold

For $0<a<n$, $m>0$ and nonvanishing tau functions, the last channel of $c_n^{(1)}$ has a double zero at $\lambda_0=m_{n-a}^2$. [FoldThreshold](TodaFluctuation/FoldThreshold.lean) proves the order in $\lambda$ and places the point within the union of the free channel continua. The identification of those intervals with the essential spectrum of a closed operator is outside this result. [FoldRegular](TodaFluctuation/FoldRegular.lean) proves the existence of a regular phase and the symmetry of both members of the chain.

1. [BridgePair](TodaFluctuation/BridgePair.lean) identifies the paired background and its last-channel probe. [Special](TodaFluctuation/Special.lean) proves commutation of the spectral derivative with two spatial derivatives. [Equations](TodaFluctuation/Equations.lean) derives both differential equations.
2. [FoldOrthogonal](TodaFluctuation/FoldOrthogonal.lean) integrates the Wronskian derivative to give $\int\sum_j u_j^2=0$. The [profile derivative](TodaFluctuation/FoldChannel.lean) is bounded on the line, square integrable at the left end and tends to a nonzero constant in the symmetric $n-a$ channel on the right. The precise limits and boundedness are in [FoldMode](TodaFluctuation/FoldMode.lean), [FoldBounds](TodaFluctuation/FoldBounds.lean) and [FoldLeft](TodaFluctuation/FoldLeft.lean).
3. [MassBound](TodaFluctuation/MassBound.lean) uses the cyclic Fourier basis to apply the earlier dimension bound. [ClosedWave](TodaFluctuation/ClosedWave.lean) constructs a solution in every closed channel. Their incoming directions are independent. This proves spanning in the whole cyclic space, including the folded sector.
4. [NoTail](TodaFluctuation/NoTail.lean) and [Obstruction](TodaFluctuation/Obstruction.lean) exclude a homogeneous correction. After subtracting the growing exponentials, every allowed correction tends to zero. The [finite difference argument](TodaFluctuation/CyclicShift.lean) removes a rate $k>0$ by $f(x+1)-e^k f(x)$, preserving square integrability and a nonzero constant limit. This works even with repeated rates. The [weak graph result](TodaFluctuation/ThresholdBlock.lean) excludes a second member above this eigenvector in $L^2$. It makes no claim that this vector spans the entire eigenspace at a degenerate energy.

#### Normalization of the derivatives

In [part 2 of the folded proof](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L300-L304), put $z=\kappa/m_n$ and $s=\sin\vartheta_a$. A single factor is $(z-s)/(z+s)=(\kappa-m_a)/(\kappa+m_a)$. Its derivative at the zero is $1/(2s)$ in $z$ and $1/(2m_a)$ in $\kappa$. The derivative in $\lambda$ contributes a further $-1/(2m_a)$ multiplying the whole $\kappa$ derivative. Also $E/\tau_j\sim e^{-m_a x-\xi}/\cos^2\vartheta_a$. [FoldProfile](TodaFluctuation/FoldProfile.lean) and [FoldDecay](TodaFluctuation/FoldDecay.lean) retain both constants. Both constants enter the nonzero tail in the integrated text.

### Wronskians and algebraic multiplicity

[Hirota](TodaFluctuation/JostFactor.lean) specifies the complex symmetric matrix, exact waves, dispersion relation, conjugation, bilinear normalization and rational exponential tails. [JostPolynomial](TodaFluctuation/JostPolynomial.lean) constructs the required rational form from multivariate polynomial quotients. [JostLeading](TodaFluctuation/JostLeading.lean) proves the derivative limits. [JostEntry](TodaFluctuation/JostEntry.lean) clears the denominators and uses independence of finitely many exponentials to get the Wronskian entries away from the real axis. [JostContinuation](TodaFluctuation/JostContinuation.lean) extends the identities as meromorphic germs. This argument does not assign finite values to poles.

The [reference plane waves](TodaFluctuation/JostFree.lean) give $\mathcal W_0$. The [change of basis](TodaFluctuation/JostFrame.lean) uses the previously proved incoming dimension bound at both ends, assuming exponential approach to the free matrix in mass coordinates and a Jost frame with the same incoming and outgoing normalization. [Triangularity](TodaFluctuation/JostTriangular.lean) controls repeated rates using independent directions. There is no assumption that all real parts are distinct. The resulting identities are

$$
\mathcal W=\operatorname{diag}(X_b)\mathcal W_0,
\qquad
\frac{\det\mathcal W^{\mathrm J}}{\det\mathcal W_0}=\prod_b X_b .
$$

Two analytic comparisons remain inputs to the isolated-eigenvalue application.

* The [scattering data](TodaFluctuation/JostContinuation.lean) include the matrix Jost–Pais identity equating the candidate determinant to the Jost ratio near the point at non-real parameters. Existence of the Jost frame is supplied there as well.
* The [local reduction](TodaFluctuation/Multiplicity.lean) writes the determinant as $g(w)\det((w-z)I-N)$, with $g$ analytic and nonzero at $z$ and $N$ nilpotent on a finite-dimensional space. Lean derives the order from the characteristic polynomial. Identifying this space with the range of the Riesz projection for the fluctuation operator and constructing the Fredholm determinant remain open in this project.

[Combine](TodaFluctuation/Combine.lean) connects the two statements. It proves that the dimension of the reduced space equals the sum of the meromorphic orders of the transmission factors. This is the precise scope of the formalization of the net count. Numerical heat-trace statements are outside this milestone.
