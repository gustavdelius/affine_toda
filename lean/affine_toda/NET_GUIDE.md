# The isolated net count for cyclic solitons

This guide records the status at milestone 9. [Milestone 10](DETERMINANT_GUIDE.md) proves the determinant factorization.

[The cyclic example in the book](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L243-L260) asks whether a zero of a transmission factor really contributes an eigenvector when a pole occurs at the same energy. [Net.isolated_net_count](TodaNet/Isolated.lean) answers this for the physical $a_n^{(1)}$ operator, for all ranks and all soliton species. See the [theorem index](NET.md) for module names and source lines.

Take $h=n+1$, $m>0$, a nonzero species $a$ modulo $h$ and a complex shift $\xi$ such that every single-soliton tau function is nonzero on the real line. Let $m_b=2m\sin(\pi b/h)$, $\theta_b=\pi b/h$, and take the principal square root $k_b(z)=\sqrt{m_b^2-z}$. For a nonconstant channel $b$ put
$$s_b=m_b\cos(\theta_a-\theta_b),\qquad
p_b=m_b\cos(\theta_a+\theta_b),\qquad
X_{ab}(z)=\frac{k_b(z)-s_b}{k_b(z)-p_b}.$$

At every isolated spectral point $z$, the physical generalized eigenspace is finite dimensional and equals the eigenspace. Its dimension is
$$m_{\rm alg}(z)=\sum_{b\ne0}\operatorname{ord}_z X_{ab}
  =\operatorname{ord}_z\left(\prod_{b\ne0} X_{ab}\right).$$
Both orders are meromorphic orders in the energy variable. [PairNet.x_eq](TodaNet/PairOrder.lean) identifies the factors with the original scattering formula at momentum $-i k_b(z)$. A simple pole contributes $-1$ even though Lean assigns a totalized value to division by zero.

### Scope of the count

| Statement | Entry point |
|---|---|
| The generalized eigenspace has an explicit independent spanning family on the whole physical sheet. | [Net.basis](TodaNet/Basis.lean) |
| The physical root space is the kernel. Its dimension is the sum of the surviving channel indicators. | [Net.classification](TodaNet/Count.lean) |
| The sum equals the signed orders and the order of the product, without excluding any pole on the sheet. | [Net.net_count](TodaNet/Count.lean) |
| A point on the sheet is an eigenvalue exactly when the product has nonzero order. No nonreal eigenvalues occur. | [Net.product_test and Net.no_nonreal](TodaNet/Support.lean) |
| Every point of the real continuum ray belongs to the physical spectrum. An isolated spectral point must lie on the sheet. | [Net.ray and Net.off_ray](TodaNet/Ray.lean) |
| Every isolated eigenvalue obeys the net count. | [Net.spectral and Net.isolated_net_count](TodaNet/Isolated.lean) |

The [book’s definition of the root space](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L30-L35) uses the union of the kernels of the powers of the shifted operator. The [sheet](TodaNet/EdgeSheet.lean) is $\mathbb C\setminus[m_1^2,\infty)$. The physical space is the sum-zero subspace of $h$ copies of $L^2(\mathbb R;\mathbb C)$. The [weak graph](TodaProof/WeakRoots.lean) uses two weak derivatives. Each link in a [physical tower](TodaContinuum/Jordan.lean) lies in this subspace. The [definition of multiplicity](TodaNet/Count.lean) takes the dimension of the span of this union. The proof checks that the span equals the union and is finite dimensional. This prevents the default value of Lean's `finrank` on infinite-dimensional spaces from giving a spurious zero.

The [physical resolvent set](TodaNet/Spectrum.lean) requires a bounded inverse on the sum-zero plane. Isolation means that a spectral point has a punctured neighbourhood in this set. The result needs no assumptions about Jost frames, Fredholm determinants, trace norms, or the absence of coincident poles. It establishes the dimension directly from weak solutions. Identifying it separately with the rank of a contour projection for this operator would require a resolvent construction.

### Why the collision contributes zero

Suppose channel $c$ has a pole. The [partner map](TodaNet/PairSwap.lean) gives $b=a+c$ with $k_b=s_b=k_c+m_a$. The [incoming wave](TodaResolvent/RegularData.lean) is
$$\psi_b(w,x)=e^{k_b(w)x}\big(U_b(x)+X_{ab}(w)W_b(x)\big).$$
Here $U_b$ approaches the channel vector on the left and vanishes on the right. $W_b$ is the channel vector minus $U_b$. At the zero, $W_c=e^{m_ax+\xi}U_b$ shows that $\psi_b$ grows in channel $c$ on the right. This accounts for one solution decaying at the left end. A second independent solution is needed to prove completeness.

Set $Q_c(w)=(k_c(w)-p_c)/(k_c(w)-s_c)$. The combination
$$F(w,x)=e^{k_c(w)x}\big(Q_c(w)U_c(x)+W_c(x)\big)-e^\xi\psi_b(w,x)$$
[vanishes at the collision](TodaNet/CollisionCancel.lean). Hence the differentiated equation for $F'(z)$ has zero source. [Normalizing by $Q'_c(z)$](TodaNet/CollisionWave.lean) gives the second homogeneous solution
$$e^{k_c x}\left(U_c+\frac{k'_c-k'_b}{Q'_c}\,x W_c\right)
  -\frac{e^\xi X'_{ab}}{Q'_c}e^{k_b x}W_b.$$
Its incoming direction is $c$ and its growing direction is $b$. The last coefficient is nonzero. The [two limits](TodaNet/Limits.lean) use the strictly positive gap $m_a$ to control the linear factor in $x$.

The pair has exchanged its two outgoing directions. Both incoming columns grow on the right, in linearly independent channels. The [involution](TodaNet/PairSwap.lean) makes this argument simultaneous for every collision, and [summing the orders](TodaNet/PairCount.lean) cancels one pole per lost zero.

### Completeness and the continuum ray

[Shifting the constant Fourier mode](TodaNet/Modes.lean) to threshold leaves physical solutions unchanged. This bounds the dimension of the left-square-integrable homogeneous solution space by $h-1$. The constructed columns achieve that bound. For each surviving zero the [first spectral derivative](TodaNet/Bound.lean) gives a left-square-integrable lift with a growing component on the right. The [independence argument](TodaNet/EdgeGrowth.lean) rules out cancellation between those lifts and the other growing columns. [Exhaustion](TodaNet/EdgeClass.lean) then excludes all longer Jordan chains.

To locate the continuum cut, the proof uses [smoothly truncated plane waves](TodaNet/PacketResult.lean) at energy $m_b^2+k^2$. The norm increases with the length of the plateau, while the two ends give a uniformly bounded residual. [Exponential decay of the perturbation](TodaNet/PairResidual.lean) bounds the remaining error. The [physical wave packets](TodaNet/EdgePacket.lean) therefore contradict any bounded inverse there, including at $k=0$. Taking $b=1$ covers the full ray $[m_1^2,\infty)$. Every point of that ray is a limit of other spectral points.

### Which eigenvalues occur?

On the sheet an eigenvalue occurs [exactly when](TodaNet/Support.lean) at least one channel $b$ satisfies
$$z=m_b^2\sin^2(\theta_a-\theta_b),\qquad s_b>0,\qquad
\big(b=a\ \text{or}\ \cos\theta_b\sin(\theta_a-\theta_b)>0\big).$$
Each such channel contributes one dimension. The [translation channel](TodaNet/Example.lean) gives multiplicity one at zero for every species.

For $a_4^{(1)}$ with $a=1$, the zero in channel 2 and the pole in channel 1 at $5m^2/4$ cancel. [Net.a4_cancel](TodaNet/Support.lean) proves zero multiplicity and absence of an eigenvector at that energy. [Net.a4_below](TodaNet/Example.lean) proves that zero is the only eigenvalue below the lowest threshold.

### Boundaries of the proof

The proof establishes the [isolated count](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L114-L126) for the cyclic soliton directly. The equivalence between eigenvalues and positive net orders holds throughout the open sheet. [Net.discrete](TodaNet/Support.lean) gives isolation there among eigenvalues. A separate resolvent argument would be needed to describe the entire spectrum off the ray, including exclusion of possible continuous or residual spectrum there.

This proof does not establish the Fredholm determinant factorization for the full cyclic potential. The [milestone 8 guide](CONTINUUM_GUIDE.md) describes that approach and the remaining comparisons. The net count on the continuum cut, the heat-trace statements and the noncyclic families are outside this result.
