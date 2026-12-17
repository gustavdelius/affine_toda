# Confluence, head orientation and twisted transfer

15 December 2026 · Codex (GPT-6)

**Verdict.** The narrow-interval argument in 38 and the generic-extension calculation in 37 fit together for every finite ADE diagram. A statement of unrestricted confluence would be false. The algebraic transfer to the matched twisted categories includes the normality test of normal.md and the order-saturation test in [blocks.md](blocks.md).

## Checks of the dimension and output formulas in 37

Use its $F(A,B)=\dim\operatorname{Ext}^1(B,A)$ and $J$ for the conjugation permutation. The mesh has $U=W-Cv$ with $W=X+Y$. By the inverse Cartan recurrence, a column of $C$ indexed by $(i,t)$ pairs on its left with $W_{i,t-1}+W_{\bar i,t-1-h}$ under $F$, and on its right with $U_{i,t+1}+U_{\bar i,t+1+h}$. Hence
$$
 F(W,W)-F(U,U)=F(W,Cv)+F(Cv,U)=D(v)+g,
$$
with $g$ as in 37. This works even for nonrigid blocks, when $D=p+\operatorname{rank}h_\gamma$ rather than just $p$. The translated terms vanish throughout any common window of width at most $h+1$ since $v$ is strictly interior. In particular if both inputs are internally commuting, $F(U,U)=F(Y,X)-g$. A single forward pair at positive gap has no reverse order and therefore yields a product of commuting fundamentals.

For a forward fundamental pair with $0<d<h$, both endpoints of their monomial cancel by rank one at the endpoint tests. For the count, in a spectral interval of width less than $h$ the only possible nonzero derived morphisms between indecomposable vertices have shift zero or one. Indeed a shift adds $h$ and conjugates, and unshifted morphisms require separation between $0$ and $h-2$. Distinct vertices in that interval cannot represent the same root. For example if they did, the symmetrized Euler product would be two, whereas
$$
 (i[0],j[d])=f_{ij}(d+2)-f_{ij}(d)\quad (0<d<h).
$$
One can instead see distinctness independently by [KKOP II Proposition 6.7 and the formula above it, pp.54–55](https://arxiv.org/pdf/2103.10067#page=54). Choose the bipartite adapted slice beginning at the bottom of the interval, with height $0$ or $1$ according to parity. The vertices in the interval fit in the slice $0\le p<h$, each representing a distinct positive root. Thus the inner product of distinct roots is at most one. As $F(U,U)=0$, the Euler product of $U$ and any one of its summands is at least two, with equality forcing multiplicity one and no maps either way to other summands. Equality follows by writing $[U]=[X]+[Y]$ and bounding each endpoint product by one. The number of summands follows by evaluating $(U,U)/2$ as in (5) of 37, with the terminal gap $h$ handled separately by the isomorphism $Y\simeq X[1]$.

## Confluence in a window and its sharp failure

In a fixed ADE interval $[a,b]$ of width $b-a\le h+1$, start with any finite multiset. Whenever two letters resonate, take the earlier one first and replace those letters by the generic extension from 37. This preserves the interior mesh class and keeps every new letter inside the original support interval. By the preceding calculation each replacement is by a commuting product, possibly empty, and the mesh vector is nonnegative and nonzero. The finite highest weight decreases by a nonzero sum of simple roots. Pair with the sum of fundamental coweights to prove termination.

To prove uniqueness, any two terminal multisets of the same class represent commuting products. Put the first of them in place of the *second* argument of [38, finite.md](short-interval.md), and take the first argument to be the empty prefix. Its certificate identifies the other terminal product with the head of the product by the unit. This proves identical highest labels, hence confluence as a multiset procedure on this interval. It also describes the iterated simple head of the word in increasing order by taking one earliest letter at a time on the left of the already reduced suffix. No claim that arbitrary reorderings of the physical word have this head follows from confluence.

Sharpness holds for every ADE type. At width $h+2$ take
$$
                       i[0],\quad i[2],\quad\bar i[h+2].
$$
Reducing the terminal pair first gives $i[0]$. Reducing the first two gives
$\prod_{k\sim i}k[1]$ together with $\bar i[h+2]$. The latter is already internally commuting since the remaining gap is $h+1$. The two results are distinct, including in $A_1$. They are simple quotients of the **same ordered word**, obtained by tensoring a pair quotient with the remaining factor. Thus it does not have simple head and is not normal. These obstructions concern a width bound, not the multiplicity of any one pole.

## Folding beyond a single pair

Work in the matched finite integral categories of [38, audit.md](head-audit.md) and use the sheet dictionary there. The external inputs are [CFM Remark 6.38, pp.70–71](https://arxiv.org/pdf/2609.08781#page=70), “both categories are Λ-monoidal categorifications of a common cluster algebra”, and [Neguț–Wang Theorem 4.7 and Corollary 4.8, p.37](https://arxiv.org/pdf/2606.02471#page=37) for the simple basis on the permitted lattice. One must apply the folding to Drinfeld coordinates with the prescribed phases. A coincidence of unbased rings would be insufficient.

Let $g$ denote a common extended seed degree. The two seed matrices differ by a skew form $\delta$ satisfying $\delta B=0$ for the common exchange matrix $B$. The formula of 38, real.md shows that for any pair $A,B'$ with at least one real input the ordered degree changes by $g(A)^T\delta g(B')$. Indeed every term of the maximum changes by exactly this amount, because every exponent in the support of a simple, including its opposite extreme, agrees modulo columns of $B$. For a reachable input this also follows directly from [CFM Theorem 5.9, p.38](https://arxiv.org/pdf/2609.08781#page=38). A composition factor of a product always has the sum of the degrees modulo columns by positivity. Thus all equality tests with such sums are independent of the extra form. In particular the ordered head transfers with one real input, as in 38.

1. **Arbitrary fundamental words.** Use [KKOP I Lemma 4.16, p.29](https://arxiv.org/pdf/1910.08307#page=29), “the following three conditions are equivalent”. Normality is equivalent to normality of the suffix and
   $$
             \Lambda(V_1,\operatorname{hd}(\text{suffix}))
                       =\sum_{j>1}\Lambda(V_1,V_j).
   $$
   The suffix head of a normal word corresponds by induction, and the extra form cancels. The new head corresponds since it can be obtained by taking the head with the real first letter on the left of that suffix head. This proves transfer of normality and of normal images for all lengths.

2. **Directional orders when one input is real.** Vanishing $o(A,B')=0$ is equivalent to the ordered leading head carrying the highest Drinfeld product. A normalized braid sends top to top for generic parameter and the top finite-weight tensor line is unique. A pole annihilates that line in the leading coefficient, and a regular specialization preserves it. This transfers vanishing with one real input. In particular the standard suffix cluster satisfies [CFM (5.10), Proposition 5.26](https://arxiv.org/pdf/2609.08781#page=46) on both sides because all its variables are real and the based map preserves highest products. In that seed, [CFM Theorem 5.17(i), pp.41–42](https://arxiv.org/pdf/2609.08781#page=41) gives the universal degree $N(A,B')=g(A)^T\Lambda_tg(B')$. Its change is the same extra form as the change in $\Lambda(A,B')$. Subtract in [CFM (5.4)](https://arxiv.org/pdf/2609.08781#page=37), $\Lambda=N+2o$. The actual normalized orders therefore agree in both directions. In particular the two fundamental cross counts agree.

3. **Simple blocks, even when both are imaginary.** Their standard words reverse to the corresponding simples. This also follows by the normal-word transfer just established, using that the standard head is the highest product. The restriction argument in [blocks.md](blocks.md) applies without change in the twisted category. As the cross count and normality of the full word agree, order saturation and the head in the saturated case transfer. In the unsaturated case with both inputs imaginary the exact order and image remain unproved by this argument.

The resulting assertions about 729 and 512 distinguish the moving sheets. They do not identify lifts differing by rapidity periods or determine a physical residue sign.
