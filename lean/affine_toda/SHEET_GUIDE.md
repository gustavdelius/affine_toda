# The physical spectrum of a cyclic soliton

This guide records the status at milestone 11. [Milestone 12](HEAT_GUIDE.md) calculates the relative heat trace.

For a regular cyclic $a_n^{(1)}$ one-soliton, the physical spectrum is exactly the continuum ray together with a finite set of isolated eigenvalues. [Sheet.classification and Sheet.nonnegative](TodaSheet/Spectrum.lean) prove the full spectrum formula and the nonnegativity assertion in [part 3 of the net count](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L144-L153). [Sheet.contour_rank](TodaSheet/Projection.lean) identifies the rank of the physical Riesz projection in [the argument for part 1](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L156-L162).

### Which energies occur?

Let $h=n+1$, take $m>0$, let $a$ be any nonzero species modulo $h$ and let the complex shift $\xi$ be such that none of the tau functions vanishes on the real axis. Write $\theta_j=\pi j/h$, $m_j=2m\sin\theta_j$. For a nonconstant channel $b$, define
$$
s_b=m_b\cos(\theta_a-\theta_b),\qquad
E_b=m_b^2-s_b^2=m_b^2\sin^2(\theta_a-\theta_b).
$$

The spectrum is real and nonnegative. Every energy in $[m_1^2,\infty)$ is spectral. Below this ray the isolated eigenvalues are precisely the $E_b$ satisfying
$$
E_b<m_1^2,\qquad s_b>0,\qquad
\big(b=a\quad\text{or}\quad \cos\theta_b\sin(\theta_a-\theta_b)>0\big).
$$
Distinct surviving channels can contribute to the same energy. [The earlier net count](NET_GUIDE.md) gives the multiplicity. The zero mode is isolated and simple. The [set of spectral points](TodaSheet/Levels.lean) is independent of the choice of regular shift. For $a_4^{(1)}$ with $a=1$ the spectrum is exactly $\{0\}\cup[m_1^2,\infty)$. At the cancelled energy $5m^2/4$ the physical inverse exists.

### From the determinant to the physical spectrum

The [weak graph](TodaProof/WeakRoots.lean) is imposed on Lebesgue $L^2$ classes with two weak derivatives. The physical space is the [closed sum-zero plane](TodaContinuum/Jordan.lean). The [resolvent set](TodaNet/Spectrum.lean) requires a bounded everywhere-defined inverse on this plane. Merely ruling out homogeneous solutions would leave the question of surjectivity open.

1. For $z$ off the ray, put $k_b=\sqrt{m_b^2-z}$ with positive real part. The two [one-sided integral operators](TodaSheet/Schur.lean) are bounded by a Schur estimate. [Weak differentiation](TodaSheet/Halves.lean) gives the [scalar inverse](TodaSheet/Green.lean) with kernel $e^{-k_b|x-y|}/(2k_b)$ for arbitrary $L^2$ data. The [finite Fourier transform](TodaSheet/ModeSolve.lean) reconstructs $R_0$ using only nonconstant channels. The [free uniqueness proof](TodaSheet/ModeUnique.lean) works at every complex energy.
2. The [bounded maps](TodaSheet/Weight.lean) $L$ and $B$ pass between the physical states and the auxiliary space with measure $e^{-m_a|x|}dx$ times counting measure. The product $BL$ is the perturbation, and $Q=LR_0B$ is [exactly the integral operator](TodaSheet/Kernel.lean) in the [Fredholm determinant proof](DETERMINANT_GUIDE.md).
3. [Sheet.birman, Sheet.inverse and Sheet.resolvent](TodaSheet/Realize.lean) give equivalent tests. On the open sheet a physical eigenfunction exists exactly when $I+Q$ has a nonzero kernel. The physical inverse exists exactly when $I+Q$ is invertible, equivalently when the determinant is nonzero. The [Konno–Kuroda formula](TodaSheet/Inverse.lean) constructs it as
$$
R=R_0-R_0B(I+Q)^{-1}LR_0.
$$

The determinant zero test from milestone 10 and the [continuum wave packets](TodaNet/Ray.lean) now account for every spectral point.

### Riesz projection and multiplicity

An [analytic family of free inverses](TodaSheet/ModeShift.lean) exists near each sheet point $z$. The nuclear expansion of $Q$ gives [compactness](TodaSheet/SchurCompact.lean). Invertibility on a punctured neighbourhood and the analytic Fredholm argument give a [meromorphic family](TodaSheet/Local.lean) whose restriction is the physical resolvent there.

For all sufficiently small positive radii, [Sheet.contour_rank](TodaSheet/Projection.lean) proves that
$$
P_r=-\frac{1}{2\pi i}\oint_{|w-z|=r}R(w)\,dw
$$
is idempotent. Its range equals the physical eigenspace, and the nilpotent part vanishes. The range is finite dimensional, with
$$
\operatorname{rank} P_r=m_{\rm alg}(z)=\operatorname{ord}_z \det(I+Q).
$$
The proof uses the [identification of the weak root space](TodaSheet/WeightTower.lean) and the [absence of longer chains](NET_GUIDE.md) already established for cyclic solitons. It does not assume a trace formula for the resolvent difference.

### Scope

The classification on the ray concerns membership in the spectrum. It leaves open the type of spectrum there, including possible embedded eigenvalues and threshold resonances. The contour results apply off the ray. The relative heat trace and the other soliton families remain separate problems.

See the [theorem index](SHEET.md) for all new declarations and their source lines.
