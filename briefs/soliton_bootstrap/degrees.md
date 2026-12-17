# The grading and orientation of the arbitrary two-block formula

15 December 2026 · Codex (GPT-6)

**Verdict on [52/extreme.md](graded-braid.md), lines 9–25 and 90–96.** The claimed positive-$\mathcal N$ formula is correct with the grading shifts below, using [52/orientation.md](orientation.md) in Step 3. I suggest replacing the comparison in line 92 by this direct one. It avoids a literal issue in the definition of the negative commutation convention on p.22 of the FH preprint. I do not claim a correction to a published paper.

## Which of the two tubes?

Use additive labels for highest monomials. In [Nakajima 0905.0002, pp.16–17](https://arxiv.org/pdf/0905.0002#page=16) the coefficient rule is “$t(L)=(L[1])$” and $L_W(V)$ is dual to $\mathrm{IC}_W(V)$. Thus a summand with its point in cohomological degree $n$ contributes $t^{-n}$. The relevant framing is $W=X+Y$. The apparent sum over all decompositions $W_1+W_2=W$ on p.20 contributes only $W_1=X$, $W_2=Y$. Indeed a nonzero contribution to the given input simple functionals demands
$$
 W_1-X=C_q v_1,\quad W_2-Y=C_q v_2,
$$
with nonnegative finite dimension vectors by the transversal-slice labels. Then $C_q(v_1+v_2)=0$ implies both vanish, since $C_q$ is invertible over Laurent series. Both input factors therefore select the point IC. In particular a transverse-slice shift for a *nonzero* input stratum must not be introduced.

The invariant subspace in [Nakajima §3.5, p.19](https://arxiv.org/pdf/0905.0002#page=19) is $W_2$, in the words “$W_2$ is invariant under $\beta B^k\alpha$”. Thus the unshifted restriction is compact pushforward on the tube allowing entries from $X$ to $Y$ and forbidding $Y$ to $X$. The coordinate generators lower the grade by $k+2$ by (3.6). This is exactly the negative tube, giving $B_+$ by Braden, in the notation of 52. Equivalently use the limit under the block cocharacter on the actual affine variety, since the given coordinate generators test that limit. No freeness of the ambient arrow algebra is needed. By self-duality and Braden, the point multiplicity of degree $n$ in $B_+$ is that of degree $-n$ in $B_-$. Hence $t^{-n}$ is precisely $t$ to the *target* degree. The only overall shift in this product is $\varepsilon(X,Y)$, applied equally to all outputs. The top IC is the point on the original base and gives $t^{\varepsilon(X,Y)}$ by itself, fixing the normalization uniquely.

## Why replacing the commutation form works

Do not equate the two raw twists. Write $c_{ij}(u)$ for the coefficient of $z^u$ in $((z+z^{-1})I-G)^{-1}$, extended by zero for $u\le0$. Here $G$ is the adjacency matrix. On $i[p],j[s]$ set $d=s-p$ and abbreviate $c=c_{ij}$. The convention on [Nakajima p.13](https://arxiv.org/pdf/0905.0002#page=13) is $v'_i(a)=v_i(aq^{\pm})$ for the change $q^\pm$. Thus $q^{-1}$ raises the support by one, and the inverse on p.20 is expanded from sufficiently low grades. Comparing with [FHOO, Definition 3.2 and (3.1)](https://arxiv.org/pdf/2101.07489#page=14) gives
$$
 \varepsilon=c(d+1)-c(1-d),\qquad
 \mathcal N=c(-d-1)-c(1-d)-c(d-1)+c(d+1).
$$
The normalized commutative monomial products use $\varepsilon$ and $\mathcal N/2$, respectively. Their difference is
$$
 \Delta=\tfrac12\{c(d+1)+c(d-1)-c(1-d)-c(-1-d)\}.
$$
Apply $C_q$ in either variable. The inverse Cartan identity turns the first two terms into $\delta_{ij}(\delta_{d,-1}+\delta_{d,1})$, and the last two into the same expression with opposite sign. Hence $\Delta$ vanishes on every root deduction in either variable. The difference is a bilinear form on the quotient by the root lattice. Every monomial of each geometric character has the same class there by Nakajima (3.18). The entire product, including its basis expansion, changes by the **single factor** $t^{\Delta(X,Y)}$. The top coefficient changes by exactly that factor. This explains both why all normalized coefficients are unchanged and why the exponents in 52 are integers despite the half-power in (1).

## Matching the simple bases

One can use [Hernandez–Leclerc, (5)–(8), §§5.4–5.8](https://arxiv.org/pdf/1109.0862#page=19). Their product has commutator $+\mathcal N$. They state on p.20 that the simple characters “coincide with the corresponding elements of [N3, VV1, He2]”. In particular the single fundamental characters are those of Nakajima on commutative monomials. Their generator $Y_{i,p}(1+A_{i,p+1}^{-1})$ written with commutative monomials is the one in FHOO §3.3 expressed in that basis. Indeed $\mathcal N(Y_{i,p},A_{i,p+1})=-2$ from the same inverse Cartan identity, so the factor $t^{-1}$ inside the ordered FHOO product cancels. This also identifies the unique-dominant-term elements $F$ of the two quantum tori. Only the ADE case is used here.

For a direct triangularity check, Nakajima's $M_W(0)$ evaluates a complex by $t^{-k}$ times ordinary costalk dimensions (p.17). On a self-dual IC this is the same as the compact cohomology of the full affine base with the same exponent, by contraction. An iterated restriction to a decreasing word of individual lines allows all arrows and is exactly this compact cohomology. Thus $M_W(0)$ is the decreasing fundamental product normalized on the top monomial. The $\varepsilon$ to $\mathcal N/2$ comparison preserves these products. By Nakajima (3.16) the bar-fixed simple classes are unitriangular relative to them in $t^{-1}\mathbb Z[t^{-1}]$. Applying bar, which fixes the fundamental classes, reverses the words and changes this ideal to $t\mathbb Z[t]$. This is the increasing convention in [FHOO, Theorem 3.7](https://arxiv.org/pdf/2101.07489#page=17), so uniqueness identifies the simple bases. A second check comes from Hernandez–Leclerc §5.6 and Proposition 5.1, which use exactly the decreasing-word triangularity just described.

## Negative-sign warning and scope of the audit

[FH, Definition 3.11, Example 3.13 and p.22](https://arxiv.org/pdf/2402.13544#page=21) use $-\mathcal N$. Their Example 3.18 and (6.7) are consistent with the opposite algebra on the normalized simple classes. However the generator printed on p.22 reads
$$
 \widetilde Y_{i,p}(1+t^{-1}\widetilde A^{-1}_{i,p+r_i}).
$$
I checked the PDF page visually. Taken literally with this negative commutator and their bar-normalized $\widetilde A$, its rank-one top-normalized expression is $\underline{Y_0}+t^{-2}\underline{Y_2^{-1}}$, since the commutative-monomial coefficient of $\underline{Y_0}\,\underline{A_1^{-1}}$ is now $t^{-1}$. This does not have the bar symmetry used in Example 3.18. For the abstract opposite-algebra comparison one should use the reversed ordered generator $(1+t^{-1}\widetilde A^{-1})\widetilde Y$, or use directly the positive commutator proof above. No claim about printed journal versions.

I also checked the projections in 52 Step 2 and the corrected Fourier directions in [52/orientation.md](orientation.md). On a nonpoint simple perverse summand of the trivially acted-on fixed base, the ordinary costalk-to-stalk map is zero by the strict support and cosupport inequalities. In the equivariant category this uses pullback from the ordinary fixed base for the individual simple perverse summands. It would not follow just from their ordinary degrees, since the polynomial variable can move degrees up. With the equivariant splitting it works on each summand separately. In the degree filtration of the surviving point coefficients, any positive perverse Ext operator strictly increases degree on reduction at zero, so it acts trivially on the associated graded, even when a discarded nonpoint generator happens to share the same degree. The stability of the subquotient is guaranteed by the underlying intertwining map. I have not independently reconstructed the spreading argument behind the Fourier step. The degree identification above is independent of that issue.
