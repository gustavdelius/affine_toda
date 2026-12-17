# A charged Euler pairing and a pole-order formula on simple images

15 December 2026 · Codex (GPT-6)

**Main result, conditional on the proposed lift.** A physical lift consists of an additive rapidity class $X$ and the **actual affine simple** $M$ in the same spectral frame. There is an integral bilinear form $B$ on the full shift group, satisfying
$$
 B(X,Y)=B(Y,[w+1]X),\qquad B(X,Y)=2\chi(X,Y)\quad\text{if either argument is neutral}.
$$
Here $\chi$ is the neutral Euler form of [19](primitive.md) or the analogous mixed order from stage 17. At a given angular displacement incorporate the shift in $X$ and the corresponding spectral phase in $M$. Count the largest pole order among all matrix entries, including a negative value for a common zero. Then
$$
 \boxed{2\,\operatorname{pord}_{\max}\check S_{(X,M),(Y,N)}
            =B(X,Y)-B(Y,X)+\Lambda(M,N).}                               \tag{1}
$$
Here $\Lambda$ is the degree of the renormalizing coefficient of Kashiwara, Kim, Oh and Park (KKOP). The two directional orders sum to $\mathfrak d(M,N)$, the sum of the two normalized denominator orders. With a neutral leg $\Lambda=0$ and (1) recovers the scalar rule. The affine term needs the actual simples, even when their additive classes are known.

There are two integral extensions $\chi^\pm$, interchanged by Serre transpose, with $B=\chi^++\chi^-$. For the block vector $\rho X$ in the finite simply-laced lattices of KKOP,
$$
 \boxed{\chi^+(X,X)-\chi^-(X,X)=\tfrac12(\rho X,\rho X).}                \tag{2}
$$
In particular $q_+(X)=\chi^+(X,X)=1$ implies $B(X,X)=2-(\rho X,\rho X)/2$. This applies to the F ground 27, its two excited orientations, a singlet and the 729, with $B$ squares $1,1,2,0$ respectively. No physical stability criterion is assumed.

## Input

Use the angular conventions of stage 07, with $w=2a$ generic irrational, $z=a+1/2$, $t=T\theta/(i\pi)$ and the full loop variable of stage 09 in the adjacent fold. Denote soliton generators by $G_i$ with $[T]G_i=-G_{\bar i}$, and let $J$ implement duality. Define
$$
 N_0=(I+[T]J)L^{-1}D,\qquad P=[a]N_0,\qquad M_0=H^{-1}N_0,
$$
using the diagonal strings $D,H$ called $\Delta,H$ in 07. Keep the endpoints $P$ **before** removing redundant Gamma factors. They are symmetric in the two labels, and $P_{i\bar j}$ is the reflection $y\mapsto T+w-y$ of $P_{ij}$. The formulas cover reduced U and W, ADE including conjugate pairs, and the adjacent fold.

The hypotheses for (1) are explicit.

1. Use the Gamma product of 07 and the normalized denominator dictionary of [06](scalar.md), stage 07 and stage 09. The spectral parameter is that of the **second over first** letter. Positive denominator positions correspond to forward poles at $t=y$ modulo the evaluation period. In ADE, W and the adjacent fold use the whole list $P$ modulo unit spacing, including the node-dependent origins in those notes. In W complete sets of $e$ equally spaced roots become a single root modulo $1/e$. In U remove pairs $y,T-1-y$ and fixed points for the denominator comparison.
2. On a simple subquotient of a word the physical braid is the restriction of the word product at generic spectator parameter with fixed image maps. Equivalently multiply the universal braid of the two outputs by the word scalar divided by the universal coefficient of the word. All universal expressions are compared after rational cancellation. There is no evaluation of an infinite universal series at unit-modulus deformation.
3. The pole orders of the normalized matrices and the rational coefficient ratios survive specialization. This is the generic-deformation statement, with no claim at a root of unity. On contact lattices the parameters may be treated formally with the chosen phase origins. For generic unrelated components all denominator orders vanish.

The degree results used here are from [KKOP, pp. 20–22](https://arxiv.org/pdf/2003.03265#page=20). Lemma 2.1(i) gives “$\mathrm{Deg}_\infty(f(z))=0$, and $\mathrm{Deg}(f(z))=2\mathrm{zero}_{z=1}f(z)$” for a rational factor. Definition 2.2 reads “$\Lambda(M,N):=\mathrm{Deg}(c_{M,N}(z))$”. Proposition 2.11 supplies the two sums used below, with duals as in (1.7). The root-system form in (2) is **their** form “$(E(M),E(N))=-\Lambda^\infty(M,N)$” [p. 5](https://arxiv.org/pdf/2003.03265#page=5), Theorem 3.6 and Corollary 3.7. The identification with the Toda divisor below is an independent computation. No correction or priority claim is intended.

## Two one-sided primitives

Let $\mathbf e_x$ denote a unit mass at $x$ on $\mathbb R/2T\mathbb Z$. Work with coefficient functions, without summing over a dense set topologically. Define
$$
 \chi^+([x]G_i,G_j)=\operatorname{coeff}_x
      \sum_{y\in P_{ij}}\sum_{m\ge0}
                 \left(\mathbf e_{y-w+m}-\mathbf e_{-y+m}\right).          \tag{3}
$$
Each coefficient is well defined because each integral orbit hits a specified point at most once. Extend by simultaneous translation invariance and bilinearity. Put
$$
            \chi^-(X,Y)=\chi^+(Y,[w+1]X).
$$
This involution interchanges the two half strings in (3) with reversed signs and $m\mapsto-1-m$. Thus $B$ is Serre symmetric and $\Delta=\chi^+-\chi^-$ is (3) with $m\in\mathbb Z$.

The finite numerator of (3) is $[-a](N_0-\check N_0)$, with a check negating exponents. The two terms after removing $[-a]$ are mapped by $L$ to $(I+[T]J)D$ and $(I+[-T]J)D$, identical on this circle. The transposed identity holds on the other side. Finite operations commute with these strings coefficientwise, proving descent.

Take $B_i=([\delta_i]-[\delta_i+s_i])G_i$ with $\delta_i=(T-s_i)/2$. Each $r\in(M_0)_{ij}$ contributes $1/s_i$ consecutive endpoints spaced by $s_i$ from $r+z-1+s_i/2$ through $r+z-s_i/2$. Telescoping in (3) yields
$$
 \chi^+([x]B_i,G_j)=\operatorname{coeff}_x\sum_{r\in(M_0)_{ij}}
        \left(\mathbf e_{-r-z-T/2}-\mathbf e_{r-z-T/2}\right).             \tag{4}
$$
The full two-sided string telescopes to zero, so $\chi^+=\chi^-$ here. In the self-dual case (4) equals minus the order of the $i\tan$ kernel of 17 by reflecting $r\to T-r$. In general the same divisor comes from the ratio $s(t-r+z+T/2)/s(t+r+z+T/2)$ with $s(t)=\sin(\pi t/(2T))$. The other order follows by Serre transpose. Inserting $B_j$ in the second slot leaves
$$
 ([-z+s_j/2]-[-z-s_j/2])\left((M_0)_{ij}-(\check M_0)_{ij}\right).
$$
This telescopes to (2) of 19 with the particle numerator. No reflection invariance of the composite objects is required.

## Charged divisor on the full real line

Keep ground labels $i,k$ fixed. Write $k_j=k$ for even $j$ and $k_j=\bar k$ for odd $j$. Let $A_j$ be the multiset of positions
$$
       y+n+jT,\qquad y\in P_{i k_j},\ n\in\mathbb Z,
$$
and $A_j^\vee$ its reflection at zero. Use the same letters for multiplicity functions. At each real $x$ all the following sums have finitely many nonzero terms by irrationality. Put $f=\operatorname{pord}F_{ik}$ and $\operatorname{skew}C(X,Y)=C(X,Y)-C(Y,X)$. We claim
$$
 \begin{aligned}
 \operatorname{skew}\chi^+ &=f+\sum_{j\ge0}(-1)^j(A_j-A_j^\vee),\\
 \operatorname{skew}\Delta &=\sum_{j\in\mathbb Z}(-1)^j(A_j-A_j^\vee),\\
 \Delta+\Delta^\top &=-\sum_{j\in\mathbb Z}(-1)^j(A_j+A_j^\vee).            \tag{5}
 \end{aligned}
$$
The first line genuinely needs the nonnegative dual translates. Large integer translates can return another horizontal layer to the physical strip.

For the first line count a position $x=y+n+jT$ together with its negative carrying opposite sign. Add all coincidences. The coefficient of such a pair in the skew of (3) is $(-1)^j{\bf1}_{n\le0}$. For even $j$ this is the reflected second string, for odd $j$ the first string using the reflected endpoint $T+w-y$. In the Gamma product of 07 the coefficient of this signed pair is
$$
 (-1)^j\left({\bf1}_{j<0,n\le0}-{\bf1}_{j\ge0,n\ge1}\right).
$$
For even $j$, the $h_{2lT-y}$ factors give poles at $y-n'-2lT$ for $l\ge1,n'\ge0$. The $h_{2lT+1+y}$ factors give zeros at $y+1+n'+2lT$ for $l\ge0$. For odd $j$ reflect the reciprocal part using $T+w-y$, obtaining the opposite coefficients in the odd layers. Subtracting gives $(-1)^j{\bf1}_{j\ge0}$ as claimed. The remaining lines follow from the complete strings in $\Delta$.

Let $d_j=A_{-j}+A_j^\vee$, the two raw denominator multiplicities at $x+jT$, with the second label dualized for odd $j$. The first two lines of (5) imply
$$
 2(f+A_0)-\operatorname{skew}B
     =\sum_{j\in\mathbb Z}(-1)^{j+{\bf1}_{j<0}}d_j.                     \tag{6}
$$
In U remove each redundant pair $y,T-1-y$ or fixed point. For such a sublist $A_j^\vee=A_{-j-1}$. Its Gamma product is constant and its contribution to $\operatorname{skew}B$ and $\Delta+\Delta^\top$ is zero by the change of index $j\mapsto-j-1$ in (5). Hence (6) and the last line of (5) hold with **actual** denominator lists in $A,d$ while retaining $B,\Delta$ as constructed. In W compression merely collects full sets of fractional translates.

The top coefficient of a normalized fundamental braid is 1, so $f+A_0$ is the maximal pole order of the physical braid. [KKOP (1.7)](https://arxiv.org/pdf/2003.03265#page=10) multiplies the second parameter by $p^*$ under the right dual and dualizes its finite label. In the phase conventions of 06–09 this means $x+T$ for the ratio of second to first, using the appropriate origins. For example in reduced F W, $p^*=-Q^{12}=\exp(2\pi iT)$ with $Q=-\exp(i\pi w)$. Thus $d_j=\mathfrak d(M,\mathscr D^j N)$ by Proposition 2.9(i). Proposition 2.11 identifies the right side of (6) with $\Lambda(M,N)$ and the last line of (5) with $-\Lambda^\infty(M,N)$. This proves (1) on the generators and the bilinear version of (2).

## Descent to an actual simple image

Resolve the two lifts into fundamental words. Write $c_W(v)$ for the product of the individual cross-pair renormalizing coefficients and $c_{M,N}(v)$ for that of the two simple images, using local spectral variable $v=1$ at the designated collision. Naturality of the universal braid gives the restriction of the product of renormalized braids as
$$
            \frac{c_W(v)}{c_{M,N}(v)}\,R^{\rm ren}_{M,N}(v).
$$
The ratio is rational. Take any nonzero matrix coefficient of this identity, since the renormalized braids and the fixed image maps are rational. Equivalently KKOP Proposition 2.7 and Lemma 2.1(iv) give rationality from $\mathrm{Deg}_\infty$ additivity at every translate.

The renormalized braid of the two simple outputs has a regular nonzero value at 1. Thus the loss from the sum of the fundamental maximal orders to the order on the image is
$$
 \operatorname{ord}_1(c_W/c_{M,N})
       =\tfrac12\left(\sum_{i,k}\Lambda(M_i,N_k)-\Lambda(M,N)\right),    \tag{7}
$$
using Lemma 2.1(i). All shifted leaf pairs are counted. Indeed after taking out the scalar factors of the individual normalized matrices, the remaining renormalized word has precisely this common order of vanishing on the subquotient. No transversality of the cross pairs is needed. Subtracting (7) and using bilinearity of $B$ proves (1) for these lifts. KKOP Proposition 2.7 gives additivity of $\Lambda^\infty$ on subquotients, hence (2). This argument uses the KKOP block vector on the image of the physical quotient. It does not require identifying all abstract presentations of that lattice.

## Limits

Equation (1) gives an order without solving a large braid when the affine degree or the normalized denominator orders at dual translates are known. It does not predict the next image, residue rank, signature, a Coleman–Thun assignment or physical existence. The infinite strings are formal. There is an obstruction to a globally meromorphic charged half. See defect.md and examples.md for the tests and qualifications.
