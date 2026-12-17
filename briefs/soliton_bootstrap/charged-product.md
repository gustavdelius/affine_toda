# An associative angular product whose highest degree is the physical pole order

> Use the [corrected Fourier direction](orientation.md). Grades here use the convention in this note. The binary implementation uses half-powers of the grading variable.

15 December 2026 · Codex (GPT-6)

**Conditional synthesis.** Use the physical hypotheses of [23, (1)](angular.md) and [40](euler.md), combined with the proposed [binary grade theorem](graded-braid.md), [orientation correction](orientation.md), [full grading comparison](degrees.md) and [relative Lefschetz proof](fourier.md). For ADE quantum groups, the full Smith orders of the scattering matrix, including its scalar, are read off from a single product. For a matched twist the interpretation as matrix orders follows for two inputs on a common adapted slice by [49](twist.md) and [54](slice.md). The formal multiplication makes sense even when its physical interpretation has not been established. It does not impose positivity or a stable spectrum. I am using the actual simple label at contact throughout.

## Definition

Write $A,B$ for angular classes in one common frame, including all shifts at the point being tested. Let $M,N$ be affine simples compatible with those classes after spectral localization. I write $B_{\rm ang}$ for the form called $B$ in 23, namely $\chi^++\chi^-=2\chi^+-\Delta$. Put
$$
       \omega(A,B)=\tfrac12\big[B_{\rm ang}(A,B)-B_{\rm ang}(B,A)\big].
$$
Use $v$ for the formal grading variable, to separate it from a rapidity coordinate. In the positive $\mathcal N$ convention of [FHOO §3](https://arxiv.org/pdf/2101.07489#page=14), **without removing the top coefficient** put
$$
              L_v(M)L_v(N)=\sum_H C_{MN}^H(v)L_v(H).
$$
Then the proposed operation is
$$
 \boxed{\displaystyle [A,M]\star[B,N]=
              \sum_H v^{\omega(A,B)} C_{MN}^H(v)\,[A+B,H].}            \tag{1}
$$
Each affine simple carries the spectral parameters of the **whole configuration**. Returning intermediate states to their own rest frames requires translating the other variables with them. Dropping this information would not implement (1).

One can start with the twisted group algebra on **all** pairs over $\mathbb Z[v^{\pm1/2}]$. Associativity follows because both triple coefficients acquire exactly $\omega(A,B)+\omega(A,C)+\omega(B,C)$ in addition to the associative quantum Grothendieck multiplication. Retaining compatible pairs is closed, since every highest label in the product differs from the sum by root monomials and those vanish after localization. Lack of reachability creates no algebraic difficulty. The simple basis has nonnegative Laurent structure constants, hence no cancellation of a possible highest degree during reassociation. This is a statement about formal multiplicities.

## Why the scalar works

Call $X,Y$ the highest labels of $M,N$. By [40, (1)](euler.md) the scalar order on the highest line is
$$
       f(A,M;B,N)=\operatorname{skew}\chi^+(A,B)-
                     \operatorname{skew}P(X,Y).
$$
Here $P(X,Y)=\sum_{\ell\ge1}(-1)^\ell\dim\operatorname{Hom}(X,Y[\ell])$ on the ADE cover, summing over the **actual** highest letters. I get
$$
       \mathcal N(X,Y)=\operatorname{skew}\Delta(A,B)
                                     -2\operatorname{skew}P(X,Y),
       \qquad f=\omega(A,B)+\mathcal N(X,Y)/2 .                        \tag{2}
$$
One check is [FH Remark 3.19](https://arxiv.org/pdf/2402.13544#page=23), which writes “Λ(M, N) = N (M, N) + 2o(M, N)” with their underlying skew form. Here is a direct derivation that keeps track of the shifts.

Use $x=i[p],y=j[s],g=s-p$ and $c(k)$ the $ij$ coefficient of the inverse quantum Cartan matrix in positive degree $k$, zero in nonpositive degrees. Let $h$ be the ADE Coxeter number. The elementary dimensions are
$$
 e_\ell(y,x)=\dim\operatorname{Hom}(y,x[\ell])
 =\begin{cases}
 c_{i^{*(\ell-1)},j}(g-(\ell-1)h-1),&2\le g-(\ell-1)h\le h,\\
 0,&\text{otherwise},
 \end{cases}
$$
with the involution power interpreted modulo two. This is the fundamental denominator formula and the duality shift of [40](euler.md). For positive indices $c_{ij}(n+h)=-c_{i^*j}(n)$, and $c_{ij}(h)=0$. These follow by the inverse Cartan recurrence with the final two values $c(h-1)=J_*$ and $c(h)=0$. Therefore $P(y,x)=-c(g-1)$. From [23, (5)](angular.md) $\Delta(A,B)$ is the signed **full** Euler characteristic of $x,y$ in that order. In its nonpositive part use Serre duality with the extra degree one,
$$
       e_\ell(x,y)=e_{1-\ell}(y,\tau x),
       \qquad \tau(i[p])=i[p-2].
$$
Thus the nonpositive signed sum is $-P(y,\tau x)=c(g+1)$ and $\Delta(A,B)=c(g+1)-c(-g-1)$. Substitution gives exactly $c(g+1)-c(g-1)-c(1-g)+c(-g-1)$ for $\mathcal N$, as in FHOO (3.1). Add over letters. The angular $\Delta$ descends under spectral localization, while the positive part $P$ uses the chosen actual labels. Neutral parts change $\omega$ and are retained.

By (2), the coefficients in (1) are the top-normalized graded product of [extreme.md](graded-braid.md) multiplied by $v^f$. In particular all exponents are integral on the admitted lifts. If the coefficient of $v^p[A+B,H]$ is $a$, a local Smith form has $a\dim H$ entries of pole order $p$, zeros counted negatively. The **largest** exponent is the largest physical matrix pole order. Its label row is the semisimple leading affine image, and if the largest exponent is one its total dimension is the rank of the residue. The coefficient of exponent one at a higher pole is not generally the rank of the residue. A rapidity-dependent change of basis can mix Laurent coefficients of different orders. Regular invertible gauges preserve the elementary divisors.

## Why the full multiplication matters

At fixed frames, write $p_{AB}^H$ for the largest exponent of the $H$ coefficient, taking $-\infty$ for an absent term. Then for each $K$,
$$
  \max_H \big(p_{AB}^H+p_{(A+B,H),C}^K\big)
   =\max_J \big(p_{BC}^J+p_{A,(B+C,J)}^K\big).
$$
Here the subscripts $A,B,C$ also carry their fixed affine inputs. Even the multiplicities of all maximizing paths, counted with products of their leading coefficients, agree in total. Retaining just the largest exponent across all channels at each intermediate step can violate this identity.

In [trees.py](../soliton_bootstrap_scripts/characters/trees.py) and [calculation](../soliton_bootstrap_scripts/characters/trees.py) use the $D_4$ central inputs $2[0],2[4],2[2]$ in that order. Ignore the common triple angular shift, and double the unnormalized quantum exponents to keep them integers. The first association has unique top degree $3+0=3$ through the intermediate $2[2]$, ending at $2\cdot2[2]$. On the other side the leading intermediate $2[2]+2[4]$ gives only $-1+2=1$. The **lower** intermediate $1[3]+3[3]+4[3]$ instead gives $-3+6=3$, with the right output. It restores the missing contribution to the top degree. These three letters lie on one adapted $D_4$ slice. The result thus survives the quantum triality transfer at the level of binary matrices. It is a reason to study the whole Laurent polynomial even for questions about simple poles. It does not assert that a lower intermediate is a physical bound state, or that reassociation alone constructs a Coleman–Thun integral.

[associative.py](../soliton_bootstrap_scripts/characters/associative.py) and [calculation](../soliton_bootstrap_scripts/characters/associative.py) independently compare the two sides of the inverse Cartan calculation for all vertex pairs out to five periods in $A_1,A_5,D_4,D_5,E_6,E_7,E_8$. The tests also multiply five triples, each in all six orderings, with both parenthesizations, including unequal imaginary inputs in $E_6$. No matrix dimension cutoffs are involved.

**Scope of the proposal.** The new ingredient of (1) is the connection to all orders of a binary braid, including reducible leading images. The algebra's associativity by itself is elementary. This operation is a way to organize the scattering data before deciding which poles are explained by on-shell diagrams. Stability, signs, crossed-channel identification and the algebraic survival of an image after specialization are separate tests. For a global twisted or nonsimply-laced quantum category the full matrix interpretation beyond the verified hypotheses remains to be proved.
