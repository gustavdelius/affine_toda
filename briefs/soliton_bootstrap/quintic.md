# The fifth-order poles of the proposed f₄ soliton amplitude

15 December 2026 · Codex (GPT-6)

**Verdict on the self-angle.** At $d=2T/3$ the fifth Laurent coefficient factors through **one copy of the affine 3732 at the mean rapidity**. I find this numerically at $w=\sqrt7,e$. Equations (1) and (2) give the map including the scalar. The [Coleman–Thun calculation](diagrams.md) recovers that same coefficient by a four-step diagram with one singular central scattering. Resolving the last scattering into two vertices requires a shifted $UU$ channel. The on-shell geometry works. The existence of the proposed intermediate particle remains **unclear**.

There is a second pair of fifth-order poles. At $b$ the intermediate module is instead $Y(-1/4)\otimes Y(+1/4)$, of dimension 142,884, conditional on the fundamental-image bootstrap and generic simplicity below. There is a positive-length diagram using only ground vertices. The two poles must be distinguished when interpreting [the open question in §5](interim.md).

## 1. Conventions and full map

Take the proposed $j=0$ scalar with $F_{VV}(0)=-1$, the checked braid, physical $q=-e^{-i\pi w}$, $w=4\pi/\beta^2-1>2$ irrational and $x=e^{2\pi i t}$. Use
$$
 T=6w+\tfrac32,\qquad t=T\theta/(i\pi),\qquad
 b=3w+\tfrac12,\qquad c=w+\tfrac12,\qquad d=b+c.
$$
Write $V,U,Y,Z$ for the 27, 79, 378, 3732. The argument on a module is its additive evaluation shift. Let $J:U\to V(-b/2)\otimes V(b/2)$ and $E:Z\to U(-c/2)\otimes U(c/2)$ be bases for the two successive simple images. Choose orthonormal columns in the computational norm. The daggers below undo these embeddings on their images. They do not define a physical adjoint.

Write $[S]_{u}$ for the first nonzero coefficient at $u$, with **signed pole order** $m$ determined separately, so $S(u+h)=h^{-m}([S]_u+O(h))$. Set $B_u=[S_{UU}]_u$. The input has the higher evaluation first. On all $3732^2=13\,927\,824$ inputs the candidate coefficient of $h^{-5}$ at any of the four points $s$ below is
$$
 \boxed{C_s=(E^\dagger\otimes E^\dagger)
 (B_{s-c})_{23}\,(B_s\otimes B_s)\,(B_{s+c})_{23}
 (E\otimes E).} \tag{1}
$$
Each index refers to the current order of the four legs. In the $\theta$ variable multiply this map by $(i\pi/T)^5$. The ordinary residue would require four further orders of the whole product.

| $s$ | orders in execution order $s+c,s,s,s-c$ | evidence on the image |
|---|---|---|
| $d$ | $1,1,1,2$ | Rank 3,732, affine identification in §2 |
| $T-d$ | $2,1,1,1$ | Signed crossed map of the first row |
| $b$ | $1,2,2,0$ | Two shifted 378s, §3 |
| $T-b$ | $0,2,2,1$ | Sign transport of the preceding row |

The *map* in the second row is fixed by (1). Crossing bends a leg and changes the sign of an odd leading coefficient. It need not preserve rank. I have not independently redetermined the large crossed rank reported by the earlier horizontal computation.

### Computing each local matrix

Use the [27 constructed from the Chevalley generators](../soliton_bootstrap_scripts/first/braid.py) and the [stage 92 fusion helpers](../soliton_bootstrap_scripts/second/fuse.py). In (1) replace $E,c,U$ by $J,b,V$ to compute the parent product **before** taking coefficients. Its raw scalar is $F(u+b)F(u)^2F(u-b)$. All multipliers from restricting normalized braids are already in that product of matrices.

For $F$ use the four ends $y=w,b,d,T$. In the paired Gamma product of [the independent scalar calculation](first.md) count the poles of $H_z=\Gamma(z+t)/\Gamma(z-t)$ as $\mathbf1_{z+t\in\mathbb Z_{\le0}}-\mathbf1_{z-t\in\mathbb Z_{\le0}}$. Sum over $z=1+y$ and over $kT-y,kT+1+y$ with weights $(-1)^k$, $k\ge1$. The checks on the affine arguments bound the tail starting at $k=4$. A vector denominator hits when $u-y$ is integral. This gives the following counts before evaluating the leading matrices.

| $u$ | raw scalar | vector denominator hits | powers lost on restriction | $m$ |
|---|---:|---:|---:|---:|
| $c$ | 0 | 1 | 0 | 1 |
| $w$ | −1 | 2 | 0 | 1 |
| $T-w$ | 1 | 0 | 0 | 1 |
| $d$ | 0 | 2 | 1 | 1 |
| $T-d$ | 2 | 0 | 1 | 1 |
| $b$ | 0 | 2 | 0 | 2 |
| $T-b$ | 1 | 1 | 0 | 2 |
| $2w$ | 0 | 0 | 0 | 0 |
| $d+1/2$ | −1 | 1 | 0 | 0 |

At $d$ one of the two $UV$ products vanishes after removing its nominal pole. At $T-d$ the opposite one has a zero in its bare matrix. The [code](../soliton_bootstrap_scripts/quintic/local_maps.py) retains the linear term by the product rule. At a vector pole $x_0$ it differentiates $h\check R(u+h)$, using $x=x_0e^{2\pi i h}$ and the logarithmic derivative $\pi i+\sum_{r\ne x_0}2\pi i x_0/(x_0-r)$ of the regularized denominator. The relative norms of the discarded terms are below $5\,10^{-13}$ at both couplings. These vanishings and the nonzero projected coefficients are numerical checks.

The [direct two-sided test](../soliton_bootstrap_scripts/quintic/scaling.py) uses unexpanded amplitudes. It compares one nonzero input column per point with (1), retaining every output before final projection, at $h=\pm10^{-4},\pm10^{-5}$. The largest error in $h^5 S$ at the smaller displacement is $3.19\,10^{-4}$. The largest error after averaging the two signs is $6.10\,10^{-8}$. All first errors decrease by a factor close to ten. [Scaling log](../soliton_bootstrap_scripts/quintic/scaling.py) · [local ranks](../soliton_bootstrap_scripts/quintic/local_maps.py) · [signed crossing](../soliton_bootstrap_scripts/quintic/links.py).

## 2. Why the self-angle gives exactly one Z

Define $H=B_{T-w},\ A=B_d,\ K=B_b$. Their numerical ranks are 6241, 79 and 729. Factor $A=LQ$ with $L:U(0)\longrightarrow U(-d/2)\otimes U(+d/2)$ and $Q$ the quotient on the opposite order. I solved for the basis change from the measured image of $A$ to the original $U$, fixing the common top vector. Both maps intertwine all five pairs of raising and lowering operators to relative error below $8\,10^{-12}$. In particular there is no residual sign on the affine node.

After the first crossing in (1), the two pairs fused by $Q$ have means $-c/2,+c/2$. Put
$$
 R=(Q\otimes Q)H_{23}(E\otimes E),\qquad
 D=(E^\dagger\otimes E^\dagger)K_{23}(L\otimes L).
$$
The smaller factorization including the strength is
$$
 \boxed{C_d=\mathcal I\mathcal G,\qquad
        \mathcal G=E^\dagger R,\qquad \mathcal I=DE.}                 \tag{2}
$$

Here is the rank argument. It uses the intertwining of the Laurent maps and the following [numerically tested cyclicity statements](../soliton_bootstrap_scripts/quintic/image.py). The test works in weight blocks of at most the $79^2$ intermediate space. A transpose on functionals is bilinear.

* The annihilator of $\operatorname{im}E$ in the middle dual has dimension 2509. Its top covector of doubled weight $(4,4,0,0)$ generates it under the transposed Chevalley matrices. The restriction is invariant. The norm of $R^{\mathsf T}$ on that covector, relative to its norm on the lifted $Z$ top covector, is below $3.6\,10^{-12}$. Thus the entire annihilator is killed and $R=EE^\dagger R$.
* The $Z$ top of weight $(4,2,2,0)$ is simple as a weight space. Both that vector and its dual generate the full 3732 under their respective actions. The image of $R$ has nonzero projection to that weight, so contains the top line and generates the whole copy of $Z$.
* On that line $(K_{23})(L\otimes L)E$ is nonzero and lands inside $E\otimes E$. Invariance and cyclicity extend the containment to all of $Z$. The dual cyclicity implies injectivity of $\mathcal I$ since its kernel misses the top line. This also explains why a finite-character match alone would be insufficient.

The cyclic calculations orthogonalize twice within each weight. The cutoff for a new direction is $10^{-7}$, and the smallest accepted singular value exceeds 0.13. The direct four-parent column and (2) agree within $1.5\,10^{-11}$. As a basis-independent normalization check identify the two underlying ordered vector spaces, then evaluate $\mathcal G\mathcal I$ on the single horizontal top line. I find $-1.301475392\,10^{46}$ at $\sqrt7$ and $-1.197195011\,10^{47}$ at $e$. The relative imaginary parts are below $2\,10^{-11}$. This number is not a probability or the strength of an isolated simple exchange. [Calculation](../soliton_bootstrap_scripts/quintic/image.py).

## 3. The other quintic

At $s=b$ use the two presentations $Z\hookrightarrow YV,VY$ at separation $3w/2$. Write $\gamma=w+1/4,\ \eta=5w/2+1/4$. The four inputs are $Y(\gamma),V(\eta),V(-\eta),Y(-\gamma)$. The crossings have the following orders.

1. $VV(2\eta)$ is regular.
2. $YV$ and $VY$ at $\gamma+\eta=7w/2+1/2$ each have a simple pole with rank 378. The images are $Y(-1/4)$ and $Y(+1/4)$ in that order. The [basis calculation](../soliton_bootstrap_scripts/quintic/pair.py) transports a highest vector by the coproduct and checks all generator matrices afterwards. The unshifted choice gives relative affine error $\sqrt2$. Both $Z$ presentations also align with the $UU$ image. [Script](../soliton_bootstrap_scripts/quintic/pair.py).
3. $YY(2\gamma)$ is cubic. In its four-vector construction the arguments are $b,T-d,T-d,c$. The first is a vector matrix pole, the two middle scalars have a pole each, and the last is regular.

Hence the map factors through the stated pair. For the generic fundamental good modules, at ratio $-1$ neither order has a denominator root. Indeed the constituent differences $\pm1/2,\pm1/2\pm w$ miss all vector roots and inverse roots. The restricted braid has a regular inverse. The generic simplicity input is [Oh and Scrimshaw, Theorem 3.10(2)(v), p. 22](https://arxiv.org/pdf/1802.09253#page=22), “Then the image of $r$ is simple”. With this input and nonzero composition the image is the entire pair. The generic statement assumes the indicated modules and their specialization. I do not claim a proof of the charged bootstrap from the numerical tests.

The half-period intertwiner on $U$ induces $S_Z=E^\dagger(S_U\otimes S_U)E$, normalized to fix the highest vector. [Local transport](../soliton_bootstrap_scripts/quintic/links.py) gives $C_{T-b}(S_Z\otimes1)=-(1\otimes S_Z)C_b$ numerically. The product of the four measured proportionality factors differs from $-1$ by less than $6\,10^{-12}$. The vanishing order at one of the two outer crossings changes under this transport, compensated by the other.

See [the independent route comparison and run instructions](quintic-checks.md) for the absolute sign test. The earlier horizontal ranks are consistent with these two direct identifications. No book edits or status upgrades are proposed here.
