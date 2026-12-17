# Two Coxeter parameters from the proposed 27 amplitude

15 December 2026 · Codex (GPT-6)

**Result conditional on the bootstrap.** The first singlet of the 27 gives the continued $f_4$ **particle-2 amplitude**. With the other three parents included, all sixteen ordered first-singlet products equal the expanded Corrigan–Dorey–Sasaki (CDS) list. Their parameters and the perturbative tests agree. Whether these solitons and bound states occur in the Lagrangian theory is a conjecture.

Assume the $j=0$ top scalar with self-fusion sign $F(0)=-1$, the proposed charged fusion images, spectral transport, the singlet contraction and no further homogeneous factor. Use long roots of squared length two, imaginary coupling $i\beta$, $w=4\pi/\beta^2-1$, physical $q=-\exp(-i\pi w)$, and generic $w>2$. Put
$$
 t=T\theta/(i\pi),\qquad T=6w+3/2,\qquad H_b=\frac{2T}{w+1/2},\qquad H_s=\frac{2T}{w}.
$$
The two parameters obey $1/H_b+1/H_s=1/6$. CDS write “$1/H+1/H'=1/6$” in [eq. (4.2)](https://arxiv.org/pdf/hep-th/9304065#page=8). Here $H_b<12$ uses meromorphic continuation outside their interval. Reading $H'$ as a soliton parameter is our interpretation.

| First-singlet CDS index | Parent | Quantum node from short end | Spectral step $s_i$ |
|---|---:|---:|---:|
| 1 | $U=79$ | 4 | $1/2$ |
| 2 | $V=27$ | 1 | 1 |
| 3 | $Z=3732$ | 3 | $1/2$ |
| 4 | $Y=378$ | 2 | 1 |

## Coupling and scalar

The direct Lagrangian test uses particle 2. With $X=\cosh\theta$ write the Born coefficient as $i\beta^2 A_{22}(X)/\sinh\theta$. The mass eigenbasis gives $c_{2222}=7-10\sqrt3/3$ and $c_{22k}^2=(0,12-6\sqrt3,0,4-2\sqrt3)$. The vector product has leading correction $i\pi D(X)/(w\sinh\theta)$. Summing the contact and three exchange channels gives $D=4A_{22}=8A_{11}$, hence $1/w=\beta^2/(4\pi)+O(\beta^4)$. The old particle-1 comparison would infer half this value. The [independent calculation](first.md) includes the other nine tree entries, mass ratios, one-loop checks and the explicit matrix tests.

Write $(y)=\sin(\pi(t+y)/(2T))/\sin(\pi(t-y)/(2T))$, $P(y)=(y)(T-y)$ and $A=\{w,3w+1/2,4w+1,T\}$. Taking the two singlet differences of $F$ gives
$$
 \frac{F(t)F(t+T-1)}{F(t+1)F(t+T)}
   =\prod_{a\in A}\frac{P(a)}{P(a+1)}
   =S^{\rm CDS}_{22}(H_b).
$$
In the expanded [CDS list on p. 9](https://arxiv.org/pdf/hep-th/9304065#page=9), $S_{22}$ uses centres $1,H/3-3,H/3+1,H/3+3$. Substitution of $T/H_b=(w+1/2)/2$ and $BT/H_b=-1/2$ yields the signed vector product. For the other parents fuse their charged endpoints, compress the pairs on the half-step legs, and perform the second difference. [Signed reduction for all sixteen entries](../soliton_bootstrap_scripts/first/blocks.py) · [calculation](../soliton_bootstrap_scripts/first/blocks.py).

The singlet masses are $2M_i\sin(\pi s_i/(2T))$. The parent ratio $M_U/M_V=2\cos(\pi(3w+1/2)/(2T))$ gives $m_{B_V}/m_{B_U}=2\cos(\pi/H_b\, (H_b/6+1))$ by the CDS $11\to2$ angle. Equivalently evaluate the left side as $2\cos(\pi/(4T))/(M_U/M_V)$. Both reduce to the CDS ratio with $H'=H_s$. The soliton mass list itself uses the complementary ordering. A single strip width gives $H_b=12-3/(w+1/2)$ and $H_s=12+3/w$, hence the opposite one-loop shifts $\mp3\beta^2/(4\pi)$.

The finite multiplier $1/[P(w+1)P(3w+3/2)]$ preserves the self-fusion by $P(y+T)=P(y)^{-1}$ and the spacing $T/3$. Integer shifts require **successive** factors, e.g. $F_{a-1}/F_a=1/P(a)$ and $F_{a+2}/F_a=P(a+1)P(a+2)$. The archived [direct comparison](../../code/rmatrix/smatrix/out/f4breather_0,0.5,1,1.5.txt) used $2T/(w+1)$. The chapter reports $2T/w$. Both miss $H_b$, as does the restricted angle picker. The archived 14 blocks and sign match at $H_b$. The independent fixed-$T$ search finds the shift $(-1,-1,0)$ alone in its 375 cases. This preserves the narrower particle-1 obstruction. It defeats the inference that the Gamma structure must change.

## Extension to charged spectators and higher levels

Let $K_{is}$ be the mixed scalar for first singlet $i$ against charged spectator $s$ as given by the transported endpoint product. Check every CDS triple in (4.3)–(4.4) from the **charged** endpoint recursion. For fusing angles $u_{ij}^k$ in strip units and $\bar u=T-u$, the identity is
$$
 K_{ks}(t)=K_{is}(t+\bar u_{ik}^j)K_{js}(t-\bar u_{jk}^i).
$$
The same identity holds with both shifts reversed. [mixed.py](../soliton_bootstrap_scripts/charge/mixed.py) checks nine triples, three cyclic choices, two orientations and four spectators, including repeated cases. It repeats these 216 comparisons with neutral CDS spectators. To retain the phase, put $v=\exp(i\pi t/T)$. A block $(y)$ evaluated at $t+d$ has zero and pole exponents $-y-d,y-d$ modulo $2T$ and limiting value $\exp(i\pi y/T)$ at $v=\infty$. Divisor and limiting value determine the rational function. The checks use rational coefficients in $w$.

There is also an all-level **scalar identity**. Assume an $n$th singlet at $T-ns_i$ with the same transport. The forward ratio of $F$ separated by $ns_i$ telescopes to $\prod_{a\in L_i(n)} K_{is}(t+a)$ with $L_i(n)=\{(2k+1-n)s_i/2:0\le k<n\}$. For $d_m=(T-ms_j)/2$,
$$
 \prod_{b\in L_j(m)} S^{\rm CDS}_{ij}(t+b)
 = K_{ij}(t+d_m)K_{ij}(t-d_m).
$$
Indeed substitute $S_{ij}(t)=K_{ij}(t+d_1)K_{ij}(t-d_1)$. Each interior argument on one side differs by $T$ from an argument on the other, and $K(t+T)=1/K(t)$ for the paired blocks. Only the two displayed ends survive. Multiply over $a\in L_i(n)$ to obtain the two-string identity. [All 256 ordered comparisons through level four pass](../soliton_bootstrap_scripts/charge/mixed.py). The higher-level external objects and their matrix residues still need to be constructed. Strip admissibility requires $ns_i<T$.

For $S_{33}$ the compact [CDS (4.6)](https://arxiv.org/pdf/hep-th/9304065#page=9) reads “$S_{33}(\Theta)=[1]_0[H/6+1]_{1/2}[H/3+1]_0[H/2+11]_{1/2}$”. Exact reduction against the expanded list immediately above succeeds with $+1$ in the last bracket and fails with $+11$. Use the expanded list. This is a separate source discrepancy from the book's own exclusion.

## What could still fail

The direct generator contractions so far include the vector self-fusion, $S_{22}$ and $S_{12}$ and selected image ranks. The next independent tests are a rank and transport check for the second level, an uncontracted fusion through $Y$ or $Z$, and Laurent maps at the higher-order poles, especially the fifth-order $ZZ$ candidate. The identities above could survive a failure of the proposed spectrum. Keep the book recommendations in [§7 of the independent report](first.md#7-suggested-corrections-for-the-editor) pending a separate editorial pass.
