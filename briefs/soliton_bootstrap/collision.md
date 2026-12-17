# A simple pole with two different leading affine images on the exceptional F cover

> The [binary recursion](binary.md) now recovers the complete product and explains the two leading labels.

15 December 2026 · Codex (GPT-6)

**Result for audit.** This example tests the proposed [whole-image formula](graded-braid.md) with [orientation correction](orientation.md) and [53's convention proof](degrees.md). Both inputs are imaginary in the sense of having a reducible tensor square. The forward pole is simple. The leading image is the direct sum of **two nonisomorphic simples**. It is thus insufficient even at positive order to use only a general cross map between independently general presentations. Here both terms are captured by the separately dominant components identified in stage 51. I also find two angular realizations of the same affine contact in the open strip. The chosen amplitude has a simple pole on one and is regular on the other. The inputs are hypothetical subquotient lifts. Their existence as asymptotic particles is not assumed or concluded.

## The algebraic test

Work in $E_6$ with $1-2-3-4-5$ and node $6$ attached to $3$. Let
$$
 X=6[0]+3[7],\qquad Y=3[3]+3[7].
$$
Both are top simples of double contacts. Their nonrealness follows from stage 49, audited in stage 53. All four slots lie in the slice for height 7 on the colour of 3 and 6 on the other colour, by the range in [49](twist.md). Hence [the adapted-slice comparison](slice.md) applies to the twist $E_6^{(2)}$ as well as the ordinary cover. There is no spectral sheet erasure.

In the normalization of (1) in [extreme.md](graded-braid.md), collision.py gives the following complete multiplicity table. Every entry occurs once in the indicated degree. The log also checks the opposite multiplication with every degree reversed and that all dimensions sum to the product of input dimensions $275639\cdot7103655$.

| Degree | Highest label | Ordinary dimension |
|---:|---|---:|
| 1 | $2[2]+4[2]+2\cdot3[7]$ | 1,038,666,504,681 |
| 1 | $3[3]+3[5]+3[7]$ | 674,794,692 |
| 0 | $X+Y$ | 798,859,188,036 |
| 0 | $3[5]+3[7]+4[2]+5[5]$ | 5,919,662,034 |
| 0 | $1[5]+2[2]+3[5]+3[7]$ | 5,919,662,034 |
| 0 | $1[3]+1[5]+3[7]+5[3]+5[5]+6[4]$ | 18,719,652,744 |
| $-1$ | $1[5]+3[5]+3[7]+5[5]+6[0]$ | 89,284,896,324 |

Thus the forward normalized residue has rank $1,039,341,299,373$. The reverse normalized pole is also simple, but its image is simple and much smaller. There is no conflict with normalized inversion since the singular subspaces map into complementary vanishing orders.

## Independent two-component calculation

Use the preprojective path convention of [46](morphism.md). A cross map runs from a $Y$-slot to a starred $X$-slot. The possible targets here are fixed under the diagram involution. Only the low target $6[0]$ occurs. There is a free scalar $u$ from $3[3]$ and a column $v$ of length two from $3[7]$. There are two coefficients $a$ in the internal matrix of $Y$, two $b$ in the already Frobenius-changed internal matrix of the target. The path bases in the log give exactly the two equations
$$
  a^t\begin{pmatrix}0&1\\1&0\end{pmatrix}v=0,\qquad
  b^t\begin{pmatrix}-1&0\\0&1\end{pmatrix}v=0.
$$
Indeed the internal paths travel $323,343$ on one side and $632123,632343$ on the other. The high cross paths are $321236,343236$. Multiplication and reduction by the mesh relations give the two displayed matrices. The low cross path times the target internal matrix has degree above the socle and there is no additional incoming internal arrow on its source. Hence $u$ is unconstrained.

After invertible basis changes this is just $\alpha v=\beta v=0$ for two row forms. Its incidence variety has two irreducible components. The first is $v=0$, with independent rows. The other is the closure of $v\ne0$ with both rows on the annihilator line. The latter is irreducible by the vector bundle description over the punctured vector plane. Both have dimension five counting $u$, and each projects dominantly to **each** input separately. The second projects to the determinant divisor in the joint input.

On the first component take $u\ne0$. The only ranks are one at the two roots $6[1],3[2]$ in the rank-deduction notation. This gives the first label of degree one. On the second use $u=1,v=(1,1)^t$. At every probe this realizes the full smaller dimension of the two path spaces, as checked from all bases in collision.py. This attains every possible generic rank and yields exactly the second label of degree one. Thus the coincidence locus supplies an actual extra summand in the **residue itself**. The normalized pole order remains the independent kernel dimension one. The still more specialized $v=(1,0)^t$ gives $1[3]+2[6]+3[3]+3[7]$, absent from the entire table. Projecting each arbitrary solution to a supposed physical species would therefore be wrong.

## Two angular lifts

Use the proposed F amplitudes with $U$ the 79, $Z$ the 3732, $T=6w+3/2$, $h=\pi/T$. A shift $r$ means an imaginary rapidity $ihr$. Compare the words
$$
 ([r_X]U,\ Z),\qquad ([r_Y]Z,\ Z),\qquad
 r_X=7w/2+1/4+m/2,\quad r_Y=2w+n/2 .
$$
Take their simple **top** subquotients. The first has spectral difference of seven slots, the second four, and the unshifted $Z$ is common. The quarter shift in the mixed pair agrees with the $U,Z$ endpoint origins of [17](../soliton_bootstrap_scripts/angular/mixed.py). Both are fixed vertices, so the half-period changes preserve the affine labels. In this common frame the four angular differences are $r_X-r_Y,r_X,-r_Y,0$.

For the top subquotients the scalar orders add on the four constituent pairs, by highest-line normalization and the subquotient hypothesis of [23](angular.md). The first two are $U,Z$ factors, the last two $Z,Z$. For $(m,n)=(-2,-1)$ all four scalar orders vanish. For $(-1,0)$ the third is $-1$ and the others vanish. The third value can be seen by inversion at $2w$. In the $Z,Z$ endpoint list exactly one $3w$ contributes the positive scalar divisor at $2w$, while none contributes at $2w-1/2$. Thus the two largest physical orders are respectively **one and zero**.

At $w=\sqrt{17}$ set $m_U=2\cos(h(3w+1/2)/2)$ and $m_Z=2m_U\cos(h(w+1/2)/2)$. In units of $h$ the centre difference is
$$
 \arg\left(\frac{m_U e^{ihr_X}+m_Z}{m_Z(e^{ihr_Y}+1)}\right)/h .
$$
It is approximately $0.245244$ and $0.089172$ respectively, both strictly inside the strip. The first pair of trial masses is approximately $3.02516$ and $4.93918$, the second $2.94609$ and $4.86304$. These numbers test the displacement only. The internal double contacts used to define the top subquotients need not have these subquotients as any physical residues. In particular the calculation does **not** add either incoming state to the spectrum and does not decide whether two exchanges, an anomalous threshold or a failure of the particle hypothesis would account for a realised example.
