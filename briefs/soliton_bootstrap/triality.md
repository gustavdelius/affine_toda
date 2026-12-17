# Two G₂ poles change their interpretation on continuing the coupling

> The [integration record](review.md) retains the cosine-law calculation. The exclusion of general Coleman–Thun processes remains open.

15 December 2026 · Codex (GPT-6)

## Why this example matters

Consider the *same scalar functions* as Corrigan, Dorey and Sasaki (CDS), [eqs. (3.7) and (3.8)](https://arxiv.org/pdf/hep-th/9304065#page=7). In their real-coupling range two extra poles are explained by on-shell diagrams. In the continuation to the candidate $g_2^{(1)}$ soliton theory, two of those diagrams lose their geometry. Both poles then have exactly the charges, masses, angles **and signed residues** for exchange of higher singlets of the 29. In fact an ordinary positive-length diagram with separate external splittings is impossible at either position under just a lower bound on the participating masses. This distinction between the two regimes could provide a physical way to test the representation-theoretic construction.

This is a conditional calculation on the continuation, not a criticism of the real-coupling proposal or a proof of the soliton field theory. In particular real-coupling particle labels alone do not include the higher singlets used here.

## Conventions and proposed assignments

Follow the 8,29 calculation. Call the two first singlets $X$ and $Y$ in CDS order, and their higher levels $X_p,Y_p$ with $X_1=X,Y_1=Y$. $X_p$ comes from the 29, $Y_p$ from the 8. Thus in the quantum labels of the classification these are $2_p$ and $1_p$, respectively. Use
$$
 T=3w+1,\quad t=T\theta/(i\pi),\quad H=\frac{6T}{T+1},\quad
 \phi=\frac{\pi}{H}=\frac{\pi}{6}+\delta,\qquad \delta=\frac{\pi}{6T}.
$$
Take irrational $w>4/3$, so $5<H<6$. Normalize the mass of $X$ to one. The masses from the charged solitons are
$$
 M=m_Y=2\cos\phi,\qquad
 m_{X_p}=\frac{\sin(p\delta)}{\sin\delta},\qquad
 m_{Y_p}=M\frac{\sin(3p\delta)}{\sin(3\delta)}.
$$
The proposed poles and relative angles are

| amplitude | $t$ | angular separation $\pi t/T$ | output |
|---|---|---|---|
| $Y,X$ or $X,Y$ | $3w/2+1/3$ | $2\pi/3-\phi$ | $X_2$ |
| $Y,Y$ | $w$ | $2\pi/3-2\phi$ | $X_3$ |

Here $m_{X_2}=2\cos\delta$ and $m_{X_3}=1+2\cos(2\delta)$. They obey the two cosine laws. For example $2M\cos(\pi/3-\phi)=1+2\cos(2\delta)$. In the first row the crossed mass lies strictly between $M$ and $m_{X_2}$. In fact its square is $1+M^2-2M\sin\delta$, with $2M\sin\delta<1$ for $0<\delta<\pi/30$. In the second row it lies between 1 and $M$, since it is $4\cos\phi\sin(\pi/3-\phi)$ and the endpoints of the $\phi$ interval are $\pi/6,\pi/5$. Within the elementary singlet towers no crossed particle fits. The next level of $Y$ already exceeds 3 since $2M\cos(3\delta)>4\cos(\pi/5)\cos(\pi/10)>3$.

**Full charge check.** Put $a=w/2$, $b=1/6$. Let $V$ denote the 8. In the integrated shift classes, using $D_x=[x]+[-x]$ and $[p]_b=[(p-1)b]+\cdots+[-(p-1)b]$,
$$
 J_{X_p}=[p]_b D_a V,\qquad J_Y=[3]_b V,\qquad D_{2(a+b)} V=V .
$$
The last relation is the exceptional determinant. The two identities are
$$
 [a+b]J_Y+[-2a-b]J_X=J_{X_2},\qquad
 D_a J_Y=J_{X_3}.
$$
Expanding the first, the only needed cancellation is $[a+3b]V+[-3a-b]V=[-a+b]V$. The second is commutativity of shifts. These are the actual rest-frame offsets and all are positive in magnitude. They imply conservation against all the singlet probes, including higher spin. The second channel uses equal angular widths despite differing levels. The first is the exceptional mixed-level entry of G W.

## Signs and direct matrix tests

The compressed diagonal endpoints for the 29 are $w+2/3,2T/3,2w+1,T$ with step $1/3$. For the 8 they are $w,2w+1/3,2T/3,T$ with step 1. For $w>4/3$ no nonterminal endpoint contributes a pole or zero before $t=1$ in the top coefficient. Thus (1) of the sign proof predicts
$$
       \epsilon_X=\epsilon_Y=-1,\qquad
       \epsilon_{X_2}=+1,\qquad \epsilon_{X_3}=-1 .
$$
In (3.7) and (3.8) the indicated numerator factors are $(2H/3-1)$ and $(2H/3-2)$. The other factors at the corresponding arguments are finite and nonzero by irrationality. Thus both are simple and (3) of the cyclic rule predicts a positive and a negative coefficient in $t$, respectively.

cds_g.py evaluates the actual printed products at opposite imaginary displacements, including every denominator and the constant blocks. It independently computes the predicted residues from the charge and sine formulas. At $w=\sqrt{17}$ one obtains

| exchange | $t$ | mass | crossed mass | $\operatorname{Res}_t$ |
|---|---:|---:|---:|---:|
| $X_2$ | 6.51799177 | 1.99846636 | 1.93104628 | +3.39530837 |
| $X_3$ | 4.12310563 | 2.99386779 | 1.57555410 | −2.28043741 |

Output covers eight irrational couplings and the simple-pole growth. The comparison is of the *signed* residues, not just moduli.

g2_quotient.py obtains the singlets directly at the corresponding charged pole positions, using the [previous independent Takács-basis braid](../soliton_bootstrap_scripts/triality/fusion.py) with $F_{88}(0)=-1$. On the 8 take reversal of the six nonzero weights, and on its two zero weights the symmetric matrix with diagonal $q+q^{-1}$ and off-diagonal 1. This pairs the incoming and outgoing arrows in the short-root strings. On the 29 use the form induced by the $8,8$ residue via the image formula. With no assumed sign for the singlet, extrapolate the full charged matrix and check the leading form against a rank-one outer product determined by its largest diagonal entry. The transmission coefficient at a generic complex argument and its residue are compared to crossing from the top coefficient. At $w=\sqrt2,\sqrt{17}$ on levels 1–3 of both towers all crossed residue discrepancies are below $2\cdot10^{-9}$. The form is numerically Hermitian of rank one in each case. Its signs for $X_1,X_2,X_3$ are $-,+,-$ at both couplings. For $Y_1,Y_2,Y_3$ the signs are $-,-,-$ at the first and $-,+,-$ at the second, as predicted by the full divisor count. Results. No positive Hilbert space is assumed.

## Why the Coleman–Thun interpretation changes

In [CDS §8, first example](https://arxiv.org/pdf/hep-th/9304065#page=16) the authors describe the first box as one “in which p, q, r are each particle 1”. For $S_{12}$ the crossed representative at $\pi/3+\phi$ uses the internal angle $2\pi/3+2\phi$. For the $S_{22}$ pole at $2\pi/3-2\phi$ their six-vertex process has two angles $2\pi/3+2\phi$ and the third $2\pi/3-4\phi$. Below $H=6$ the former exceeds $\pi$ and the latter is negative. Just evaluating analytic zeros at those arguments does not demonstrate a physical on-shell process. The different $S_{22}$ box at $2\phi$ has inner angle $4\phi<\pi$ here and does **not** suffer this obstruction.

For a stronger test assume all participating masses are at least $m_X=1$. This holds for the two elementary singlet towers and the two ground solitons in this range. Indeed, in units of the 8 the lightest singlet has mass $4\cos(\pi w/(2T))\sin\delta<4\sin(\pi/30)<1$. Use strictly positive propagation lengths, trivalent mass vertices and elastic crossings. Exclude contracted vertices treated as elementary higher couplings. Consider a diagram with four separate external splittings. There is no bound on the number of interior vertices. In a reciprocal diagram the four exterior triangles have base offsets adding to at most $2\pi$ in total. The sum of the two offsets on each exterior side is the opening $\psi$ of its two daughters in the momentum plane. At an external mass $m$ their masses $l,r\ge1$ imply
$$
 m^2=(l-r)^2+4lr\cos^2(\psi/2)\ge4\cos^2(\psi/2).
$$
Thus an $X$ requires at least $2\pi/3$ and a $Y$ at least $2\phi$.

1. In $X,Y$ scattering the four openings require at least $4\pi/3+4\phi>2\pi$. This excludes every such diagram, at every angle.
2. In $Y,Y$ scattering let the smaller parallelogram angle be $v<2\phi$. Each of its two opposite $v$ corners requires at least one incident triangle with base offset $\gamma\le v/2<\phi$. These are two different triangles. The sine law gives $\sin\psi\le M\sin\gamma<\sin(2\phi)$. Since $\psi\ge2\phi$ and $\phi<\pi/4$, each of these openings must exceed $\pi-2\phi$. The remaining two are at least $2\phi$ each, again impossible. The second pole has precisely $v=2\pi/3-2\phi<2\phi$.

This argument rules out a **separate** anomalous threshold of the ordinary positive-length type. A graph joining two exterior legs at a trivalent coupling already requires an intermediate particle at the direct or crossed mass. It is not an alternative explanation avoiding that particle. The angular argument would need review for massless particles, new states below $X$, or elementary higher vertices. It shows why classifying these singularities using the real-coupling spectrum without continuing the kinematics would be misleading.
