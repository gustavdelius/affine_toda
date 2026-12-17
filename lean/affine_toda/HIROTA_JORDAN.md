# N-soliton solutions and Jordan completeness

## Main Lean statements

After `import TodaProof`, use `#check` with any of the following names.

| Theorem | What it gives |
|---|---|
| [`Toda.Waves.solution_of_regular`](TodaProof/WavesBridge.lean) | The general cyclic Hirota equation, including tau zeros |
| [`Toda.Waves.regular_slice`](TodaProof/WavesBridge.lean) | Canonical energy and momentum from the soliton parameters |
| [`Toda.Control.incoming_bound`](TodaProof/Contraction.lean) | Dimension bound for the left kernel |
| [`Toda.WeakDomain.jordan_chains`](TodaProof/WeakRoots.lean) | Basis and dimension in the weak operator domain |
| [`Toda.WeakDomain.block_step`](TodaProof/Blocks.lean) | The shifted operator lowers the chain index by one |
| [`Toda.WeakDomain.simple_iff`](TodaProof/Blocks.lean) | Criterion for semisimplicity at the spectral point |

## Hirota equation

[WavesBridge](TodaProof/WavesBridge.lean) proves the [differential bilinear equation](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part3-classical/10-solitons.qmd#L49) for the [explicit cyclic N-soliton sum](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part3-classical/10-solitons.qmd#L112). The number of constituents is arbitrary and finite.

* `Toda.Waves.solution_of_regular` takes nonzero species and nonvanishing pair denominators. Interaction numerators and individual tau functions may vanish. The equation is global in real space and time.
* `Toda.Waves.regular_slice` proves [`prp-hirota-energy`](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part3-classical/11-reality.qmd#L32) from the parameters. It takes $m>0$, real $\beta\ne0$, nonzero species, $\operatorname{Re}\cosh\theta_i>0$, nonzero leading interaction product and nonvanishing tau functions on the chosen slice. It supplies the differential equation used in the [density and integral proofs](ANALYSIS.md).

The conclusion includes positive masses, both total derivatives, absolute integrability and

$$E=\sum_i M_i\cosh\theta_i,\qquad P=\sum_i M_i\sinh\theta_i,\qquad M_i=2h m_{a_i}/\beta^2.$$

### Proof by a finite determinant

[Waves](TodaProof/Waves.lean) puts $P_i=-i\exp(\theta_i+i\pi a_i/h)$ and $Q_i=-i\exp(\theta_i-i\pi a_i/h)$. The two light-cone rates divided by $m$ are $P_i-Q_i$ and $P_i^{-1}-Q_i^{-1}$. [Cauchy](TodaProof/Cauchy.lean) evaluates every principal minor of $K_{ij}=(P_i-Q_i)/(P_i-Q_j)$ by eliminating the smallest index. With $u_i=\omega^{ja_i}E_i$ the tau function is $\det(I+\operatorname{diag}(u)K)$.

[CauchyShift](TodaProof/CauchyShift.lean) identifies the cyclic neighbours with rank-one updates. [Mixed](TodaProof/Mixed.lean) works over $\mathbb C[\epsilon,\delta]/(\epsilon^2,\delta^2)$ to keep the value, both first derivatives and the mixed derivative. [Deform](TodaProof/Deform.lean) cancels the Cauchy denominator in the varying terms. [RankTwo](TodaProof/RankTwo.lean) reduces the resulting determinant update to a $2\times 2$ identity. [Determinant](TodaProof/Determinant.lean) combines these results. [CauchyContinue](TodaProof/CauchyContinue.lean) scales all amplitudes together. At scale zero the determinant is one, so the identity holds near zero. Analytic continuation to scale one removes the temporary invertibility condition.

## Jordan chains

[WeakRoots](TodaProof/WeakRoots.lean) formalizes the basis assertion of [`thm-jordan-chains`](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L49). The theorem `Toda.WeakDomain.jordan_chains` gives equality of the root space and the span, independence in $L^2$ and dimension $\sum_c p_c$. [Blocks](TodaProof/Blocks.lean) gives the action on the basis and proves that every root vector is an eigenvector or zero exactly when every $p_c\le 1$.

### Hypotheses and conventions

* Work in mass coordinates for a finite-dimensional complex matrix potential $V$. Its entries are continuous with finite limits at both ends. At the left end write $V(x)-zI=\operatorname{diag}(k_i^2)+R(x)$, with $\operatorname{Re}k_i\ge0$. [Exponential](TodaProof/Estimate.lean) bounds each absolute row sum of $R$ by $C e^{d x}$ sufficiently far left, for $d>0$. The closed index set consists exactly of the $i$ with $\operatorname{Re}k_i>0$.
* [Channels](TodaProof/Classification.lean) packages the data used from [hypothesis R](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L37). For each closed channel there is a classical analytic solution family, a common scalar transmission factor across its components of finite order $p_c$ at $z$, and the analytic half-line data of [Tails](TodaAnalysis/HalfLines.lean). The incident and growing fields have the specified leading exponentials in independent directions at $z$. Only positivity of their rate real parts is needed. No distinction of rates or masses is assumed.
* [Local](TodaAnalysis/Local.lean) records a sufficient interpretation of analyticity for the spatial derivatives. The local solution must permit two spatial derivatives in the spectral expansion. The weak regularity argument below concerns arbitrary generalized eigenvectors. It does not require those vectors to belong to analytic families.

### How the completeness proof works

1. [Tail](TodaProof/Tail.lean) separates leading directions at the left end and at the right end modulo $L^2$. [TailEdge](TodaProof/TailEdge.lean) identifies the obstruction at index $p_c$ as a nonzero multiple of the growing mode modulo $L^2$. Below $p_c$ the [earlier domain proof](TodaAnalysis/Domain.lean) gives admissible coefficients.
2. [LeftControl](TodaProof/LeftControl.lean) proves that a left-square-integrable homogeneous solution and its derivative tend to zero at $-\infty$. [Bound](TodaProof/Bound.lean) estimates $f_i'-k_i f_i$ by integrating forward. It estimates $f_i$ forward again if the channel is open or at threshold, and backward from $b$ for a closed channel with $f_i(b)=0$.
3. For $M=\sup_{x\le b,i}|f_i(x)|$, these estimates give $M\le M C e^{db}/d^2$. [Contraction](TodaProof/Contraction.lean) chooses $b$ sufficiently negative. Then the closed values at $b$ determine the solution on the left and [ODE uniqueness](TodaProof/Uniqueness.lean) determines it everywhere. Evaluation into the closed coordinates is injective. The independent channel heads therefore span the left kernel. An [alternative count](TodaProof/TailCount.lean) starts from an asymptotic expansion and separates oscillatory terms by finite differences. The direct proof needs no such expansion.
4. [Left](TodaProof/Left.lean) and [Classification](TodaProof/Classification.lean) remove successive chain levels. A possible extra lift differs from a combination of known coefficients by a left-admissible homogeneous solution. The first excluded terms are independent modulo right $L^2$, which forces their coefficients to vanish.
5. [Classes](TodaProof/Classes.lean) and [ClassSpan](TodaProof/ClassSpan.lean) transfer the result to equivalence classes. [WeakZero](TodaProof/WeakZero.lean), [Primitive](TodaProof/Primitive.lean) and [Regularity](TodaProof/Regularity.lean) show that weak solutions with continuous inhomogeneity have classical representatives. Induction along a weak chain gives the reverse inclusion. The graph uses weak first and second derivatives tested against compactly supported $C^1$ functions. [WeakUnique](TodaProof/WeakUnique.lean) proves that the graph is single-valued.

This establishes the dimension of the generalized nullspace, including embedded and threshold cases satisfying the assumptions. For isolated eigenvalues the separate identification with the rank of a Riesz projection is outside the proof. Verifying hypothesis R for a particular soliton and the Fredholm determinant comparison are also separate questions.
