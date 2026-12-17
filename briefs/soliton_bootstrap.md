# The soliton bootstrap and the floating Coxeter numbers

Research synthesis · 17 December 2026 · Codex (GPT-6) · working notes for the editor

**Why can the same quantum scattering theory have two different classical limits?** Start with the spectrum. In a non-simply-laced theory there are two elementary angular displacements. The Coxeter period fixes one linear combination. Changing the coupling changes how much of the period each displacement accounts for. In the two limits the mass ratios become those computed from the affine roots and from the affine coroots. In between, the same two displacements also locate poles. This suggests a way to ask how much of the bootstrap survives the interpolation.

Three results make that question tractable.

* A **graded Coxeter translation** relates the two displacements. A neutral excitation is represented by the difference of two charged rays. Taking that difference turns the charged mass vector into the particle mass vector. In the exceptional examples this explains why two complementary Coxeter parameters occur together.
* The first singlet of the **27 in $f_4^{(1)}$** fits particle **2**. The tree coupling, the mass drift and all sixteen ordered first-singlet amplitudes agree under the stated scalar and fusion assumptions. This changes the interpretation of the earlier exclusion. The first singlet of the 79 supplies particle 1.
* **Pole order and leading image** can be calculated separately from physical state selection. A graded product explains why projection onto a resonant simple can lower the order and why the leading coefficient can have several simple summands. Even a fifth-order pole can have a single fundamental as its image.

The mass and pole calculations test a proposed bootstrap. They leave three physical questions open. Which scalar does the field theory choose? Which modules represent asymptotic particles? Which singularities are accounted for by on-shell intermediate scattering alone?

[Report decisions](soliton_bootstrap/review.md) · [Derivations and report guide](soliton_bootstrap/README.md) · [Reproduce the calculations](soliton_bootstrap_scripts/README.md) · [Machine-readable predictions](soliton_bootstrap_scripts/results)

## 1. Two classical ends of one quantum family

Delius, Grisaru and Zanon introduced the coupling-dependent Coxeter number in the mass formulae and scattering blocks. They call it “a ‘renormalized’, coupling constant dependent Coxeter number” in [their discussion of the bootstrap](https://arxiv.org/pdf/hep-th/9201067#page=4). Corrigan, Dorey and Sasaki (CDS) describe [“particle masses ‘floating’ between the classical masses of the partners in each pair”](https://arxiv.org/pdf/hep-th/9304065#page=4). Their [exceptional formulae](https://arxiv.org/pdf/hep-th/9304065#page=8) include a reciprocal relation for $F_4$. The problem here is to understand why these relations appear in soliton fusion. The [source notes](soliton_bootstrap/sources.md) compare the quantum dual Coxeter number of Delius, Oota's deformed Coxeter element, the two-parameter Cartan matrix of Fring, Korff and Schulz and earlier breather calculations.

Use real Toda coupling $g$, longest root squared length two, $z=g^2/(4\pi)$, lacing number $e$, ordinary finite Coxeter numbers $h,h^\vee$, and $L=e h^\vee$. Write $h_{\rm end}$ for the denominator in the **dual classical mass formula**. The two different meanings of “dual” matter here. The finite quantum diagram in the third column is the transposed diagram used for the soliton calculation. The affine dual in the second column determines the other classical Lagrangian.

| Physical Toda | Affine dual | Quantum path | $e$ | $h$ | $h^\vee$ | $L$ | $\kappa$ | $h_{\rm end}=\kappa h^\vee$ | $H$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| $b_n^{(1)}$ | $a_{2n-1}^{(2)}$ | $C_n$ | 2 | $2n$ | $2n-1$ | $4n-2$ | 1 | $2n-1$ | $2n-B/2$ |
| $c_n^{(1)}$ | $d_{n+1}^{(2)}$ | $B_n$ | 2 | $2n$ | $n+1$ | $2n+2$ | 2 | $2n+2$ | $2n+B$ |
| $f_4^{(1)}$ | $e_6^{(2)}$ | $F_4$ | 2 | 12 | 9 | 18 | 2 | 18 | $12+3B$ |
| $g_2^{(1)}$ | $d_4^{(3)}$ | $G_2$ | 3 | 6 | 4 | 12 | 3 | 12 | $6+3B$ |

The usual proposed coupling dictionary in this normalisation is

$$
 f=\frac{B}{2}=\frac{z}{\kappa+z},\qquad
 H=(1-f)h+f h_{\rm end}=\frac{h+z h^\vee}{1+z/\kappa}.
$$

Under coroot duality $z^*=e/z$ and $\kappa^*=e/\kappa$, so $f^*=1-f$. Exchanging the two ends leaves $H$ unchanged. The different choice of $\kappa$ for $b_n$ explains why its $H$ decreases. Interpolation of $H$ is linear in $f$. The underlying mass ratios, such as $\sin(\pi i/H)/\sin(\pi/H)$ in $c_n$, vary nonlinearly. The bootstrap constrains $H(B)$. The all-orders identification of $B$ with a Lagrangian coupling needs additional physical input.

### A better coordinate for the angles

Measure rotations in full turns. Set

$$
 a=\frac{1}{h+z h^\vee},\qquad c=\frac{z}{e(h+z h^\vee)},\qquad
 h a+L c=1,\qquad \lambda=L c .
$$

Then every fixed pair of integers $(j,k)$ gives an angle with the interpolation law

$$
 j a+k c=(1-\lambda)\frac{j}{h}+\lambda\frac{k}{L},
 \qquad \frac1H=a+\frac{e}{\kappa}c .
$$

This is the same family in a different coordinate. The two fractions $f$ and $\lambda$ coincide only in special cases. For example at $z=2$ in $F_4$, $f=1/2$ while $\lambda=3/5$. The midpoint $H=15$ has reciprocal $(2/5)/12+(3/5)/18$. An angular label has a definite limit at either end even when its pole cancels against a zero there. Consequently a list of limiting angles alone cannot identify the classical interactions.

## 2. Where the two rotations come from

Number each quantum path from its short end. Write $r_i=e$ on a short vertex and $r_i=1$ on a long one. In the order of the table these lists are $(2,\ldots,2,1)$, $(2,1,\ldots,1)$, $(2,2,1,1)$ and $(3,1)$. Work over a field $\mathbb k$. Take a graded variable $u$ of degree one. Put $R_i=\mathbb k[u^{r_i}]$ over $S=\mathbb k[u^e]$. Use the upper triangular algebra $\mathcal O$ with entry $R_j$ at $i\le j$, multiplying by the inclusions. This is a polynomial version of a [Geiß–Leclerc–Schröer order](https://arxiv.org/pdf/1812.09663#page=11).

Let $P_i=\mathcal O e_i$ be the left projectives, $X$ raise the generator degree by one, and $\tau=\nu_S[-1]$ be relative Nakayama translation followed by the inverse cohomological shift. Set $D=X^e\tau$. On finite-length support $D[2]$ is the Serre functor. With $r=h/2$, the [graded period](soliton_bootstrap/period.md) reads

$$
 X^b\tau^r\simeq[-1],\qquad
 D^r (X^{-1})^{er-b}\simeq[-1],\qquad 2(er-b)=L .
$$

Here $b=1,n-1,3,3$ in table order. A cohomological shift negates the class, a half-turn on its momentum. Assign $a$ turns to $D$ and $c$ turns to $X^{-1}$. The second identity gives exactly $ha+Lc=1$ on this lift. **The category supplies a relation between rotations.** To locate the quantum theory on that line one still needs the angular character, i.e. how a shift acts on momentum.

For the proposed soliton theory set $g=i\beta$, $w=4\pi/\beta^2-1$, $q=-\exp(-i\pi w)$, $T=rw+b/e$ and $t=T\theta/(i\pi)$ for rapidity difference $\theta$. Use generic irrational $w>2$ for the working strip $0<t<T$. The grade shift $X$ advances $t$ by $1/e$, and $\tau$ advances it by $w$. Hence

$$
 a=\frac{w+1}{2T},\qquad c=-\frac{1}{2eT},\qquad
 \angle(\tau)=a+ec,\qquad \angle(DX^{-r_i})=a+r_i c .
$$

Substitution of $z=-1/(w+1)$ gives precisely §1. Here $\lambda<0$. The soliton tests probe a meromorphic continuation **outside** the real interpolation interval. This distinction is essential when tracking which poles lie in the strip. In the supporting calculations letters such as $a,c$ sometimes denote *unnormalised* steps in $t$. Convert a displacement $\Delta t$ to turns by dividing by $2T$.

### Charged and neutral masses are the two null vectors

The neutral tower at vertex $i$ is $N_i(m)=P_i/u^{mr_i}P_i$. The resolution by multiplication by $u^{mr_i}$ gives its class $(1-X^{mr_i})P_i$. Write $\mu_i$ for the charged mass and $m_i$ for the first neutral mass. The chord between the two charged momenta has length $2\mu_i\sin(\pi r_i/(2eT))$. Removing a common scale gives

$$
 m_i \propto [r_i]_c\,\mu_i,\qquad
 [s]_c=\frac{\sin(\pi s c)}{\sin(\pi c)},\quad [s]_0=s.
$$

For comparison across the two classical ends continue this *ratio*. The overall scale of the chord goes to zero at $c=0$. Introduce the tridiagonal matrix

$$
 K_{ii}=2\cos\big(\pi(a+r_i c)\big),\qquad
 K_{i,i+1}=-1,\qquad K_{i+1,i}=-[r_i/r_{i+1}]_c .
$$

In this convention the [charged mesh](soliton_bootstrap/mesh.md) gives $K\mu=0$. If $W=\operatorname{diag}([r_i]_c)$, then $WK=K^{\mathsf T}W$. Indeed the only unequal adjacent pair is $(e,1)$. Thus $K^{\mathsf T}m=0$. The symmetriser needed to transpose the deformed Cartan matrix is precisely the factor obtained by forming a singlet. This relates a physical operation to the [two-parameter Cartan construction](https://arxiv.org/pdf/hep-th/9907125#page=28).

**Independent endpoint check.** [interpolation.py](soliton_bootstrap_scripts/interpolation.py) takes the affine simple roots $\alpha_i$ including the negative highest root, solves $\sum n_i\alpha_i=0$ for the primitive positive marks and forms $\sum n_i\alpha_i\alpha_i^{\mathsf T}$. It repeats both steps with $2\alpha_i/(\alpha_i,\alpha_i)$, so even the marks are recomputed. The square roots of the nonzero eigenvalues agree after rescaling with the left null vector at $\lambda=0,1$ for $B_n,C_n$ at $2\le n\le9$, and $F_4,G_2$. The check compares unordered spectra at the ends and labelled trigonometric ratios at six values of $\lambda$, including a negative one. It does not determine interacting couplings or the exact change of variables.

For $G_2$ one can see both limits without a computer. The last row gives $m_2/m_1=2\cos(\pi/H)$ in particle order, so the ratio runs from $\sqrt3$ to $2\cos(\pi/12)$. In $F_4$ set $p=\pi(a+c)$, $s=\pi(a+ec)$. In particle order the vector is proportional to

$$
 (\sin p\sin 2s,\ \sin 3p\sin s,\ \sin 2p\sin 2s,\ \sin 3p\sin 2s).
$$

Here the second angle is indispensable. In both exceptional cases $2b=(e-1)r$. It follows from the period that

$$
 \frac1{H_b}=a+c=\frac{w+1-1/e}{2T},\qquad
 \frac1{H_s}=a+ec=\frac{w}{2T},\qquad
 \frac1{H_b}+\frac1{H_s}=\frac2h .
$$

$H_b$ is the continued particle parameter $H$. The short-end soliton angle gives $H_s$. Interpreting the CDS complementary parameter $H'$ this way is part of the proposal. The general period holds in all four families. The exceptional reciprocal relation uses the extra equality on $b$.

### What stays fixed as the masses move?

There is a useful test of the interpretation in terms of two rotations. Put $x=\pi(a+ec)$ and $y=\pi(a+c)$, and let $K_s$ be $K$ with both angles multiplied by the integer $s$. Use the polynomial form of the sine quotients at removable singularities. Write $\Phi$ for the sum of the undoubled angles on the diagonal of $K$, counting each vertex once.

| Physical family | $\Phi$ | Value from the period | $\det K_s$ | Singular harmonics |
|---|---|---|---|---|
| $B_n$ | $(n-1)x+y$ | $\pi/2$ | $2\cos(s\Phi)$ | odd $s$ |
| $C_n$ | $x+(n-1)y$ | $\pi/2$ | $2\cos(s\Phi)$ | odd $s$ |
| $F_4$ | $2x+2y$ | $\pi/3$ | $2\cos(s\Phi)-1$ | $s\equiv\pm1\bmod 6$ |
| $G_2$ | $x+y$ | $\pi/3$ | $2\cos(s\Phi)-1$ | $s\equiv\pm1\bmod 6$ |

To see this, absorb $s$ in $x,y$. A string of $k$ identical vertices of angle $x$ has determinant $U_k(x)=\sin((k+1)x)/\sin x$ by expansion along the last row. Appending the other vertex gives $2\cos y\,U_{n-1}(x)-2\cos(x-y)U_{n-2}(x)=2\cos((n-1)x+y)$. Reverse the path and interchange $x,y$ for the other series. In $F_4$ expand across the central edge to obtain $U_2(x)U_2(y)-2\cos(x-y)U_1(x)U_1(y)$. In $G_2$ subtract $1+2\cos(x-y)$ from $4\cos x\cos y$. The last two rows follow by the addition formulae.

Thus the determinant detects the same harmonics throughout the interpolation. At a singular harmonic, the first $n-1$ equations determine the right null vector up to scale because every superdiagonal entry is $-1$. **The kernel line can move while the allowed spins stay fixed.** At spin one its transpose partner gives the particle masses. At higher spin the calculation predicts candidate charge ratios. Identifying these with conserved operators of the quantum theory is a further step. [The interpolation check](soliton_bootstrap_scripts/interpolation.py) tests the determinant through harmonic 36. See also the [first-singlet probe calculation](soliton_bootstrap/singlet.md).

### Why keep both lifts of an exchange?

After forgetting the displacement $D$ the [two exchange triangles](soliton_bootstrap/exchange.md) give the two terms of the non-simply-laced T-system. One lengthens and shortens a string. The other produces strings on neighbouring vertices, splitting an incoming string into residue classes at a change of root length. Restoring the displacement gives different physical angles for the same pair of incoming neutral states.

For two lightest first singlets the openings are $t=1/e$ and $t=w+1-1/e$, or $-\pi B/H_b$ and $2\pi/H_b$ in radians. The former gives the second level of particle 1 on continuation and leaves the positive strip for real $B>0$. The latter gives particle 2 in $G_2$ and particle 3 in $F_4$. For the proposed amplitudes the [diagonal orders](soliton_bootstrap/neutral-orders.md) count the middle summands with multiplicity. This is a concrete test of the grading information that an exchange relation by itself forgets.

## 3. What happened to the exceptional soliton bootstrap?

### The 27 and the coupling check

Use the proposed $j=0$ scalar with $F_{VV}(0)=-1$, the specified charged fusion images and spectral transports, singlet contraction and no extra homogeneous factor. In $F_4$ put $T=6w+3/2$. The first singlet of a parent of step $s_i=r_i/e$ is at $T-s_i$. Its mass is $2\mu_i\sin(\pi s_i/(2T))$.

| Particle in CDS order | Charged parent | Quantum vertex | First singlet | Second singlet |
|---|---|---:|---|---|
| 1 | $U=79$ | 4 | $T-1/2$ | $T-1$ |
| 2 | $V=27$ | 1 | $T-1$ | $T-2$ |
| 3 | $Z=3732$ | 3 | $T-1/2$ | $T-1$ |
| 4 | $Y=378$ | 2 | $T-1$ | $T-2$ |

The decisive check starts from the Lagrangian. Write the tree term as $i\beta^2 A_{22}(\cosh\theta)/\sinh\theta$ and the corresponding term from the 27 singlets as $i\pi D_{\rm tree}(\cosh\theta)/(w\sinh\theta)$. In the mass basis the contact coupling is $7-10\sqrt3/3$ and the four squared cubic couplings are $(0,12-6\sqrt3,0,4-2\sqrt3)$. Including the exchange diagrams gives

$$
 D_{\rm tree}=4A_{22}=8A_{11},\qquad
 1/w=\beta^2/(4\pi)+O(\beta^4).
$$

The particle-1 assignment inferred half the required slope. The earlier search also missed $H_b=2T/(w+1/2)$, whose one-loop shift is opposite to that of $H_s=2T/w$. The [independent calculation](soliton_bootstrap/first.md) covers the tree matrix, one-loop ratios, lifts and spectator tests. The [short scalar derivation](soliton_bootstrap/breathers.md) reduces all sixteen ordered products to the **expanded** CDS list, retaining signs. The compact $S_{33}$ expression requires separate care. The old exclusion survives for the specified particle-1 comparison. It cannot exclude the whole 27 construction. Neither the finite search over lifts nor the Born term fixes all CDD freedom.

### The next singlets and the fifth-order poles

The [second singlet calculation](soliton_bootstrap/second-checks.md) tests the leading matrix on the 27 and 79 directly. For 378 and 3732 it uses cancellation between the two invariant contractions at a doubled pole and a nonzero outer product. Scattering the resulting line through a 27 tests the full transported state, including its phase and leakage. The worst reported relative error over the four parents at $w=\sqrt7,\exp(1)$ is below $2.3\times10^{-10}$. These are numerical checks on the stated channels.

For $ZZ$ there are **four** fifth-order poles in two crossing pairs. Write $S(t_*+\epsilon)=\epsilon^{-5}C+O(\epsilon^{-4})$. The question is about $C$. Computing the ordinary residue would require four more orders.

| $t_*$ | Leading image or rank under the bootstrap inputs | Physical interpretation |
|---|---|---|
| $4w+1=2T/3$ | One $Z$ at the mean rapidity, rank 3,732 | A four-step diagram with singular central scattering gives the coefficient. Resolving the centre requires a shifted $UU$ channel whose particle status is open. |
| $2w+1/2$ | Product of two 27s on different sheets and a 3732, rank 2,720,628 | Crossed alternatives with a shifted 378 need full contractions. |
| $3w+1/2,\ 3w+1$ | Product of two 378s, rank 142,884 | At the first point there is a positive-length diagram using ground vertices. The other coefficient is related by transport. |

The [coefficient calculation](soliton_bootstrap/quintic.md) works through the embedding of $Z$ into two 79s. Four local $UU$ maps and the two external embeddings specify the whole linear map without allocating a square matrix of side $3732^2$. The [diagram analysis](soliton_bootstrap/diagrams.md) separates positive geometry, equality of Laurent coefficients and admission of intermediate particles. Crossing involves a partial transpose, so the large rank change in the first two rows is possible.

## 4. A calculation of order and image

The same word can occur at different lifted angles. Store both its angular class $A$ and its actual affine simple $M$. Localisation forgets the neutral difference of rays. This explains how the same normalised matrix can occur with different scalar orders. Throughout, a pole counts positively, a common zero negatively, and order zero means a nonzero regular leading map.

1. **Fix the lift and scalar.** For each pair of constituents subtract its normalised fundamental order from its physical order. The sum is the signed scalar order $s$ for the highest-word lift. Any further dressing contributes its own order. Equivalently, the [angular Euler form](soliton_bootstrap/euler.md) counts the primitive with its two expansions. A skew bilinear twist of the graded multiplication is [associative](soliton_bootstrap/charged-product.md) because its total exponent on three factors is the sum over the three pairs.
2. **Multiply the actual simples.** In the integral simply laced component of the cover use a vertex $i$ and a spectral slot $p$ for a letter $i[p]$. Keep different sheets distinct. Write $L(X)$ for the simple with highest label $X$, a multiset of letters. Use the bar-invariant graded simple basis. Divide the product by its highest-word coefficient and call the resulting coefficients $a_{Z,d}$ in degree $d$.
3. **Read the extreme grade.** Under the [graded braid comparison](soliton_bootstrap/graded-braid.md), with its [orientation correction](soliton_bootstrap/orientation.md) and [folding assumptions](soliton_bootstrap/transfer-audit.md), the prediction is

$$
 d_+=\max\{d:\exists Z,\ a_{Z,d}\ne0\},\qquad
 p_{\rm phys}=s+d_+,\qquad
 \operatorname{im} C\simeq\bigoplus_Z L(Z)^{\oplus a_{Z,d_+}} .
$$

Here $C$ denotes the first nonzero coefficient. Reversing the normalised product uses the bottom grade with opposite sign. This gives an isomorphism class and multiplicities. The absolute coefficient and its embedding require a separate calculation as in §3. The comparison with actual braids is a research input, especially in transferring from the cover. Associativity belongs to the **full** graded product. In the $D_4$ example $2[0],2[4],2[2]$, choosing only the highest intermediate grade gives 3 or 1 according to bracketing, in the [test's doubled raw units](soliton_bootstrap_scripts/characters/trees.py). The full product gives 3.

### Three levels of complexity

**Ground pairs.** Fix a slope in $w$ and a relative spectral sheet. Count which direct ends and crossed starts reach a given intercept. This gives the physical order. For an interior contact with lower and upper tail orders $m,n$ and $m>0$, the [reflection rule](soliton_bootstrap/ground.md) gives $2+n-m$ strongly commuting fundamental factors in the leading image. Consecutive sink reflections on the cover determine their labels. In $G_2$, the two cubic contacts of $29$ with $29$ have tails $(1,2)$ and $(2,1)$. They give respectively three 8s on different sheets (rank 512) and one 29. In $F_4$ the three tail types $(2,3),(3,3),(3,2)$ give the three ranks at the quintics. For the central type the peak loses one order from six.

**A string against an arbitrary simple.** The [interval rule](soliton_bootstrap/intervals.md) decomposes a graded chain at each vertex into intervals $[r,s]$ in steps of two. A Kirillov–Reshetikhin string $[p,t]$ sees exactly the intervals satisfying $p\le r\le t\le s$ on the right parity. This counts the surviving normalised order. Varying the boundary recovers the image label. Four signed orders in a rectangle cancel any additive constituent scalar. In the $29\times329$ example, projection lowers the normalised order from three to one and the physical order from six to four. The surviving simple has dimension 7,287. The [matrix tests](soliton_bootstrap/interval-checks.md) include the vanishing of both discarded coefficients and leakage out of the target, as well as the rank.

**Two general resonant simples.** The [binary construction](soliton_bootstrap/binary.md) recovers both labels from complete interval profiles. Commuting prefixes and the exchange appending one site to a string determine a crossing by triangular division in a shorter spectral window. Straighten inversions, then use bar triangularity to recover simples. This is a terminating calculation given the stated one-sided and graded-ring inputs. Keeping only the two mutual orders loses information.

### Why the second summand matters

On $E_6$ with chain $1-2-3-4-5$ and 6 attached at 3 take

$$
 X=6[0]+3[7],\qquad Y=3[3]+3[7].
$$

The constituent order three becomes one on the two highest simples. The degree-one part contains both

$$
 L(2[2]+4[2]+2\cdot3[7])\quad\text{and}\quad L(3[3]+3[5]+3[7]).
$$

Their dimensions are 1,038,666,504,681 and 674,794,692. The much smaller term cannot be discarded. In local coordinates $\alpha,\gamma$ for the two internal maps, a generic cross map gives just the first term. On $\alpha\gamma-\gamma-1=0$ the kernel gains a dimension. This costs one condition and both projections remain dominant. The resulting family has the same dimension as the generic family. It gives the second label. Conversely the [triple-contact example](soliton_bootstrap/binary.md) has a jump of one in codimension two. That component contributes below the top.

This suggests keeping separately dominant components of maximal dimension. It is a **conjectural shortcut**. It agrees with graded multiplication on the 1,165 ordered short-span $E_6$ cases, including cases with no forward column. The [full table](soliton_bootstrap_scripts/results/F-binary.csv) contains 5,908 placements with a possible forward column. Of 290 predicted splits, 149 images were checked directly and 141 remain predictions. Crossing verifies orders, which need not determine ranks. In the full list 3,114 orders still rely on geometry alone. All seven positions in the [triality table](soliton_bootstrap_scripts/results/G-binary.csv) have direct checks. These are algebraic tests. The incoming simples have yet to be selected as physical solitons.

## 5. What the reports changed

The [integration record](soliton_bootstrap/review.md) goes claim by claim through the interim review. Its Landau assessment was incomplete. Earlier exploratory calculations also included failed assertions after printed successes. The reproduction package rebuilds the retained results with exit checks. It excludes abandoned searches and their logs.

| Investigation | Retained conclusion | Change to the programme |
|---|---|---|
| [Prior art and the spinor channel](soliton_bootstrap/prior-art.md) | The two classical series have rank-two precedents. Under the regime-I hole identification, inversion of the lattice density equations gives the same spinor phase kernel as the proposed $a_{2n-1}^{(2)}$ Gamma product. | Keep the channel assumption explicit. Agreement of that kernel leaves the full matrix identification open. Distinguish a known normalised R-matrix, a scalar and a spectrum. |
| Early mesh, scalar and charged-channel work | An angular class keeps track of shifts invisible to the affine label. The choice of expansion matters in taking orders. | Keep angular lifts through every fusion. Recompute ranks at several generic deformations and track zeros. |
| Graded comparison and transfer | One can work with two filtrations of the same product and with the full graded simple expansion. | The Fourier identifications in the early argument were reversed. Read the correction and the lattice audit before using the comparison. |
| Exceptional scalar review and independent rerun | The particle-2 assignment restores the coupling and the expanded scalar bootstrap. | Test actual matrix channels. A match of scalar functions alone leaves the physical spectrum open. |
| Threshold and selection reports | Some positive-length diagrams reproduce coefficients. The neutral filtration works on finite grading windows. | Withdraw the sign discriminator and unrestricted charged stability rule. An empty added site can change the latter. Probe tests give exclusions under hypotheses. |
| Subsequent work on projections | The graded calculation recovers order lost to projection and detects split images. | Seek a geometric multiplicity rule. A generic cross map and a count of all separately dominant components both fail. |

The [finite-window construction](soliton_bootstrap/stability.md) gives an elementary chamber at diameter $p<e(w-1)$. [Sharper ranges and local wall calculations](soliton_bootstrap/walls.md) improve this for specific ranks and parities. The triality example at $T=14$ has 16 earlier middle terms, 56 new arrows and 16 triples. The count 489 is conditional and local. Extrapolating it to $3\sqrt{17}+1$ would require tracking actual extension maps. The [residue controls](soliton_bootstrap/selection.md) show why the sign of a continued pole cannot select a state. Even a first-pole sign argument needs absence of intervening zeros. Known continued channels fail the proposed positivity test.

## 6. The next mathematical questions

1. **Construct duality on the angular data.** The period singles out two integral gradings. At the level of angles the exchange $(h,L,a,c)\mapsto(L,h,c,a)$ preserves the period and interchanges the ends. Find the corresponding change of lattice, symmetriser and vertex labels for each affine dual. The $b_n$ step $a+2c$ is a useful obstruction to a naive swap. Test the whole signed divisor and the higher-spin eigenvectors, including cancellations at the endpoints. A mass identity alone is insufficient.
2. **Determine what fixes the angular character.** Separate the exact ratio of the two rotations from its perturbative calibration. Compare the two expansions of the same blocks around the dual classical Lagrangians, with the root normalisation and $B$ convention fixed. Find which analytic, crossing and fusion conditions constrain homogeneous factors that are invisible at first order.
3. **Follow a channel as the coupling changes.** Start with the two exchanges of particle 1 in §2. Track zeros, the signed leading map and the stability of the extension across a wall. Use the $G_2$ last-level exception as a control. Establish which finite windows glue to a global stability condition and where they fail. A correspondence with the real classical limits would need an explicit continuation prescription.
4. **Recover multiplicities geometrically.** Test a kernel jump of two on a codimension-two locus for longer words. Compare local intersection multiplicities with the graded coefficients. Then lift the result back to angular orders and test a nontrivial crossed pair.
5. **Complete the physical audit.** Resolve the shifted $UU$ line in the self-angle quintic and the remaining crossed contractions. Require positive lengths, allowed internal states, internal zeros and the correct signed matrix coefficient. Retain an unresolved category. No pole-counting rule by itself proves closure.

The immediate target is a construction in which coroot duality acts on the graded data **before** evaluating them at a coupling. That would explain why the same quantum family can carry two classical mass spectra and would give sharper tests than fitting $H$ to masses alone.
