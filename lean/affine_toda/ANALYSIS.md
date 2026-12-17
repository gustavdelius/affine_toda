# Hirota densities and the Jordan-chain domain

## Part III · Energy and momentum

[Energy](TodaAnalysis/Energy.lean) proves `Toda.Hirota.regular_slice` for [`prp-hirota-energy`](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part3-classical/11-reality.qmd#L32). For a finite ordered set of constituents the conclusion includes both spatial total derivatives, absolute integrability, positive masses and

$$E=\sum_i M_i\cosh\theta_i,\qquad P=\sum_i M_i\sinh\theta_i,\qquad M_i=2h m_{a_i}/\beta^2.$$

The two primitives on the slice are
$$B_E=\frac{2}{\beta^2}\sum_j\frac{\partial_x\tau_j}{\tau_j},\qquad
B_P=-\frac{2}{\beta^2}\sum_j\frac{\partial_t\tau_j}{\tau_j}.$$
The theorem identifies their spatial derivatives with the [canonical densities](TodaSpectral/Theta.lean), using the bilinear pairing of the complex fields.

The inputs are $m>0$, real $\beta\ne0$, nonzero cyclic species, $\operatorname{Re}\cosh\theta_i>0$, a nonzero full interaction product and nonvanishing of every tau function on the chosen slice. Division by zero in Lean returns zero, so a pole in a pair factor cannot satisfy the product hypothesis. The explicit [subset sum and pair factors](TodaAnalysis/JetsData.lean) implement [`eq-n-soliton`](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part3-classical/10-solitons.qmd#L112). The remaining input `Solution` says that this sum satisfies the [differential Hirota equation](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part3-classical/10-solitons.qmd#L49) for every $x,t,j$. [WavesBridge](TodaProof/WavesBridge.lean) now proves the equation from the pair factors for general $N$.

1. [JetsBilinear](TodaAnalysis/JetsBilinear.lean) identifies the spatial and temporal derivatives of the finite sum. The momentum calculation uses $q_i=m_{a_i}\sinh\theta_i$, while the exponent contains $-q_i t$.
2. [Stress](TodaAnalysis/Stress.lean) differentiates the bilinear equation and cancels neighbouring terms in the cyclic sum. [Characteristic](TodaAnalysis/Characteristic.lean) applies this in both light-cone directions. Each stress vanishes near the vacuum end. [Continuation](TodaAnalysis/Continuation.lean) clears the denominators and uses real analyticity to propagate the identity through possible zeros away from the slice.
3. [Combine](TodaAnalysis/Combine.lean) recovers both densities. [StressLift](TodaAnalysis/StressLift.lean) differentiates the fields using a logarithm of the ratio to the base value so that crossing the principal branch cut poses no problem. `hirota_energy` allows any choice of base logarithms. [JetsIntegral](TodaAnalysis/JetsIntegral.lean) identifies the spatial primitives and applies the convergence results of [TodaSpectral](SPECTRAL.md).

## Part V · Jordan chains

[Domain](TodaAnalysis/Domain.lean) proves the domain argument in Step 1 and the self-orthogonality conclusion of [`thm-jordan-chains`](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L49). Fix one channel and a transmission zero of finite order $p$ at $z$. For the matrix Schrödinger expression $T=-\partial_x^2+V-z$ and $\chi_j=\partial_\lambda^j\psi(\cdot,z)/j!$ the main results are

| Declaration in `Toda.Domain` | Conclusion |
|---|---|
| [`normalized`](TodaAnalysis/Local.lean) | The power series coefficients equal the indicated normalized derivatives. |
| [`relations`](TodaAnalysis/Domain.lean) | $T\chi_0=0$ and $T\chi_{j+1}=\chi_j$ as functions. |
| [`chain_member`](TodaAnalysis/Domain.lean) | For $j<p$, every $T^k\chi_j$ with $0\le k\le j$ lies in $H^2$, and $T^{j+1}\chi_j=0$. |
| [`chain_neutral`](TodaAnalysis/Domain.lean) | For $p\ge2$ and symmetric $V$, $\int \chi_0^{\mathsf T}\chi_0=0$ with no conjugation. |

The [half-line data](TodaAnalysis/HalfLines.lean) use the analytic parts of [`hyp-R`](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L37). On the left $\psi$ is analytic into $L^2$. On the right $\psi-XG$ is analytic into $L^2$. Each component has a pointwise analytic representative. [Representatives](TodaAnalysis/Representatives.lean) uses convergence in measure and subsequences to match Taylor coefficients almost everywhere. The zero of $X$ then removes the contribution of $XG$ for $j<p$. No decay of $G$ is required.

[Local](TodaAnalysis/Local.lean) spells out the interpretation of analytic solutions used here. One may supply a local analytic realization in a normed space of $C^2$ functions with bounded evaluations of the value and second derivative. Together with the pointwise spectral equation this gives `ClassicalFamily`. Alternatively, one may provide the spatial regularity of the coefficients and the validity of termwise second differentiation directly. Deriving that regularity from pointwise analyticity alone remains outside this result.

[Schrodinger](TodaAnalysis/Schrodinger.lean) uses continuity and finite limits at both ends to bound each entry of $V$. The recurrence then gives $\chi_j''\in L^2$. [Sobolev](TodaAnalysis/Sobolev.lean) bounds the first derivative by a unit-step Taylor estimate and Fubini, and proves both weak derivative identities against compactly supported $C^1$ test functions. [SobolevGreen](TodaAnalysis/SobolevGreen.lean) integrates by parts twice to prove the bilinear Green identity.

This library works on classical representatives. The [subsequent proof](README.md) treats completeness, including the obstruction to higher lifts, and passage to equivalence classes. The Fredholm determinant comparison is separate.
