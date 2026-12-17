# What the pole and stability tests can decide

15 December 2026 · Codex (GPT-6)

## Replace the physical conclusion of stage 89

**The phase gap locates a pole of the proposed amplitude. The sign supplies no independent spectrum test.** Keep the block derivation in [§7](stability.md#7-scattering-at-the-first-wall), including its restrictions to the indicated chambers and its no-zero estimate. For a real scalar on the imaginary axis, $S(0)=1$ and a first positive simple pole at $x$ with no intervening zero imply $S(\xi)>0$ for $0<\xi<x$. Taking the limit of $(\xi-x)S(\xi)$ from below gives a negative residue. The conversion to $-i\,{\rm Res}_\theta$ multiplies by $\pi/T$. The no-zero hypothesis matters. Even $S(\xi)=(y-\xi)(x+\xi)/((y+\xi)(x-\xi))$ with $0<y<x$ has $S(0)=1$, inversion symmetry and a **positive** first pole.

Independently expand [CDS (3.9–10)](https://arxiv.org/pdf/hep-th/9304065#page=7), using $B=(H-6)/3$. [signs.py](../soliton_bootstrap_scripts/charge/signs.py) checks the G first products in both orders against the inverse mesh. It counts divisors and checks two-sided residue scaling at 75 digits. For $11\to2,11\to1,12\to1,22\to2$ the angles in units $\pi/H$ are $2,2H/3,H-1,2H/3$. At $H=6T/(T+1)$, $T=3\sqrt{17}+1$, the four residues are $(-0.303378,-0.406687,-0.303378,-2.098242)$. They are all positive at $H=6+\sqrt2$ and $12-\sqrt3$. These are checks of continued fusions. Positivity would reject the very channels used as controls.

For G set $m=p+1-3j$, $x_*=(p+2-T)/6$. In the first denominator string, successive shifts from the minimum are $a+b/3$, $0\le a<j$, $0\le b<m$. The minimum is $-x_*$. The competing zero at $1/3-x_*$ exists only when $m\ge2$. In the second denominator family, and in the numerator families, all arguments stay separated from this small region for the cases below. Thus the collision at $T=p+1$ cancels the pole there for $m\ge2$ and reverses its residue across that value. For $m=1$ the next step, if present, is one. The claim in review §3.2 about every diameter needs this qualification.

| Diameter and levels | Sign just above $p+1$ | Sign just below | Sign at $3\sqrt{17}+1$ |
|---|---|---|---|
| 12, $(1,10),(2,7),(3,4)$ | − | + | − |
| 12, $(4,1)$ | − | − | − |
| 13, $(1,11),(2,8),(3,5),(4,2)$ | − | + | + |

[Values and mass gaps](../soliton_bootstrap_scripts/charge/signs.py) use offsets $\pm\sqrt2/10$ for the two sides. For the mass test use $M_1=1$, $M_2=2\cos(\pi w/(2T))$ in quantum order and $b_{i,n}=2M_i\sin(\pi n s_i/(2T))$ for $ns_i<T$. Compare $b_1^2+b_2^2\pm2b_1b_2\cos(\pi x_*/T)$ to all their squares, where $b_1,b_2$ refer to the two incident levels. No direct or crossed mass matches at either diameter. The smallest absolute **mass** difference at diameter 12 is about $0.00043049$. This excludes the elementary list at this sample to the stated precision. Other composites, missing input states and anomalous thresholds remain possible. Reserve “semi-positive” for a demonstrated change across the specified coupling interval. Do not import a positivity rule from real coupling.

## Replace the charged rule of stage 82

**Withdraw the unrestricted selection rule** at stage 82 line 5. Read every “keep” or “precisely” in the prediction list as an inequality in the indicated chart. The fork and path Euler matrices and chart calculations may still be used in those charts. The resulting lists carry no unconditional spectrum interpretation.

Here $p=w+1/3$ is a coupling variable and $T=3p$. It is unrelated to the integer diameter above. Use the upper coefficient $S=-e^{i\pi/3}$, $z=e^{-i\pi/T}$, and $\theta_M(U)=\Im(e^{-i\pi\phi_M/T}Z(U))$. For $a=b=c=1$ the rank-64 extension $C$ has rows $(1,2,2,1)$ and $(0,1,2,2)$. Repeating the last column preserves the partial differences and charge. The new arrow is invertible on every self-extension by the short exact sequence of the two columns. Restriction and insertion are inverse there. End and self-Ext¹ persist, and the new vertex and relation terms cancel in the Euler form, so rigidity persists.

The upper source at a new last site $k$ can be deleted. The quotient has charge $dS z^k$ for omitted dimension $d$. The kernel's weight is
$$
 d\sin(\pi(2p+k+\phi_M)/T).
$$
For $C$ only, $\phi_C=-(p+3)/2$ gives $d\cos(\pi(k-3/2)/T)$. At $k=4$ it vanishes at $p=5/3$, explaining the loss of the original $1<p<2$ range. The sine oscillates. The review's specific cosine and one-sided threshold do not apply to every object. For arbitrary fixed phase and $T>1$ each negative half-period has length $T$ and contains an integer. Pick one beyond the old support. The violating subobject extends by identities at all later sites, with unchanged weight. This proves eventual failure under unrestricted enlargement for any nonzero upper tail.

[selection.py](../soliton_bootstrap_scripts/charge/selection.py) enumerates preimages of subspaces in $\mathbb F_3^2$ using the actual three lines and a fourth line, along with all thin prefixes. At $w=\sqrt{5/3}$ the minima for $X,Y,C$ change from $(0.474304,0.391721,0.180864)$ to $(0.474304,0.159622,-0.040932)$. [Calculation](../soliton_bootstrap_scripts/charge/selection.py) includes the coupling grid. The negative cut is defined by deleting a source and works over any field. The interval proof for the two inputs is in stage 85. For the ground 729 comparison add both the transverse cut and the realised offset loophole to stage 82 §ground, line 86. Exclusion with restricted interior masses cannot exclude those algebraic offsets.

## Status of the repair

Use stage 86 as a necessary test **under H**, a slicing on the charged ladder with the prescribed probes semistable at the indicated lifts. A failed Hom inequality excludes semistability under H. Passing it gives only an upper bound on possible survivors. The equivalence between the local chart inequalities, the probe bounds and absence of a negative admissible cut is restricted to the two families and hypotheses of families.md. The one-sided estimates there are all represented by the original checker, which samples up to 120 triples per case. [bounds_full.py](../soliton_bootstrap_scripts/charge/bounds_full.py) uses the same incidence solver but exhausts every admissible triple at its first four couplings, 402 triples and 1,450 inequalities. [Calculation](../soliton_bootstrap_scripts/charge/bounds_full.py). This tests the inequalities and does not construct a slicing.

[Stage 87 §1](row.md) gives a slicing on one neutral row. For a concrete distinction take $T<d<2T$ integral in length, with $I_{0d}$, and ray phase $\phi(R_a)=-a$. Every nonzero proper subobject is a prefix $I_{0h}$ with phase $(T-h)/2$ higher than $(T-d)/2$ by $(d-h)/2<T$. Thus even unrestricted ordinary subobjects show no negative weight. But $I_{0d}\to R_0$ violates Hom ordering, and the HN factors are $R_d[-1],R_0$ in that order. The long interval refutes sufficiency of test 3 outside the two families. The row contains no charged scattering data.

The implication from stability to an asymptotic state, and the interpretation of HN factors as internal lines, are separate physical hypotheses. A test must predict a channel before its diagram or known spectrum is used. Require directed momentum balance, positive lengths, admissible internal masses, the actual zeros and pole orders and the leading residue map. An intermediate zero cancelling a propagator is already part of the generalised Coleman–Thun mechanism.
