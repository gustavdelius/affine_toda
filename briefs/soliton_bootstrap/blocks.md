# A two-block obstruction for arbitrary highest monomials

15 December 2026 · Codex (GPT-6)

**Status.** Independent derivation using normal.md. In particular the mixed-orientation statement of [37](geometry.md) passes. There is a precise test for using that argument even when neither input is a product of commuting fundamentals. The pole here is the normalized *affine* order.

Write $X,Y$ for finite multisets of ADE spectral vertices, also for the corresponding sums of indecomposables in $D^b(Q)$, and $L(X),L(Y)$ for the simple modules of those highest labels. Set $W=X+Y$, $p=\dim\operatorname{Ext}^1(Y,X)$. Take $\epsilon$ to be the concatenation of the decreasing standard word for $X$ and the decreasing standard word for $Y$. The two blocks themselves may be reducible products. For a generic $\gamma:Y\to X[1]$ form
$$
 X\xrightarrow{i}U\xrightarrow{\pi}Y\xrightarrow{\gamma}X[1],\qquad
 h_\gamma:\operatorname{Hom}(X,Y)\longrightarrow
 \operatorname{Ext}^1(X,X)\oplus\operatorname{Ext}^1(Y,Y),\quad
              f\longmapsto(\gamma f,f[1]\gamma).
$$

**Result.** The following conditions are equivalent.

* $h_\gamma=0$.
* The word $\epsilon$ is normal.
* $o(L(X),L(Y))=p$.

If so, the leading affine image and the head of $L(X)\otimes L(Y)$ are both $L(U)$, with the indecomposable multiplicities of $U$ as the highest monomial. When the test fails the order is strictly smaller than $p$. No claim about equality or inequality of the putative labels alone is needed in that event. In general the order loss is **not** $\operatorname{rank}h_\gamma$.

## Identification of the linear space and of the label

By [Fujita Corollary 4.8, p.20](https://arxiv.org/pdf/1911.12693#page=20) the affine graded variety sits in the arrow space of the quiver having $\dim\operatorname{Ext}^1(y,x)$ arrows $y\to x$. The proof uses “an admissible ideal” of relations, with all terms of path length at least two. Thus $P=E(\epsilon)$ is a linear space of dimension $p$ in the variety. It consists of all **cross-block** arrows from the $Y$ copies to the $X$ copies. This is true even if some grades occur on both sides. Every length-two product of these block matrices vanishes.

Here is an independent shortcut for the comparison with the derived triangle. Write $X_0,Y_0$ for the vertex-semisimple modules of the frozen algebra. Then $P$ identifies with $\operatorname{Ext}^1_\Lambda(Y_0,X_0)$, since every off-diagonal arrow tuple gives an extension and changing the splitting cannot change these maps. [Keller–Scherotzke Theorem 2.7, p.7](https://arxiv.org/pdf/1303.2318#page=7) give “a canonical δ-functor” $\Phi$ taking vertex simples to the indicated indecomposables, with the property that two frozen representations “lie in the same stratum if and only if” their images are isomorphic. In their [§5.20, p.33](https://arxiv.org/pdf/1303.2318#page=33) it is obtained as “the composition of the δ-functor Ω with a triangle equivalence.” In particular the connecting maps respect pushouts and pullbacks and give a linear map
$$
            P\longrightarrow\operatorname{Ext}^1(Y,X).
$$
Linearity follows also by the diagonal and codiagonal construction of the Baer sum. A zero connecting map forces the image of the middle module to be $X\oplus Y$. Hence that module is in the same stratum as the semisimple zero-arrow point, whose stratum is just the point. The extension splits. This proves injectivity, and the dimensions agree by the arrow count. Thus a generic point really does correspond to a generic connecting map, even for higher-dimensional extension spaces. [Fujita Theorem 4.11(ii), pp.21–22](https://arxiv.org/pdf/1911.12693#page=21) identifies the stratum label with the indecomposable monomial of $U$.

## The dimension defect

For any $S$ in the derived category write
$$
 r(S)=\operatorname{rank}\bigl(\operatorname{Hom}(S,Y)\xrightarrow{\gamma\circ-}
                    \operatorname{Ext}^1(S,X)\bigr),\quad
 l(S)=\operatorname{rank}\bigl(\operatorname{Hom}(X,S)\xrightarrow{f\mapsto f[1]\gamma}
                    \operatorname{Ext}^1(Y,S)\bigr).
$$
At $z=(j,t)$, $r(z)=v_{j,t-1}$ and $l(z)=v_{j,t+1}$ in the notation of 37. For the first identity the long exact sequence gives the Hom drop from $W$ to $U$ at $z$ as $r(z)+r(z[1])$. The Hom matrix is the path matrix with generating series $(I+Jq^h)(I-Gq+Iq^2)^{-1}$ for adjacency $G$ and involution $J$. Applying the mesh difference in the first argument and cancelling the common translate $1+[1]$ on finite supports gives $W-U=Cv$. This determines $v$ uniquely by its leftmost nonzero coefficient. The second identity follows by Auslander–Reiten duality, since the transpose of the map defining $l(z)$ is the map defining $r(\tau^{-1}z)$ and $\tau^{-1}$ adds two slots.

The dimension of the regular stratum is
$$
 D(v)=\sum_{j,t}v_{j,t}(W_{j,t-1}+U_{j,t+1})=l(W)+r(U).
$$
For a check, the graded framed representation space has dimension
$\sum v_{j,t}(W_{j,t-1}+W_{j,t+1}+\sum_{k\sim j}v_{k,t-1})$.
Subtract $\sum v_{j,t}^2$ for the free base changes and $\sum v_{j,t}v_{j,t+2}$ for the moment equation. The linearized equation is onto at a regular point. An annihilator under trace duality is a degree-two family intertwining all arrows and killing the generating images of the framing, hence vanishes. Generation follows from stability and costability as described by [Keller–Scherotzke, p.7](https://arxiv.org/pdf/1303.2318#page=7). Substitute $U=W-Cv$ to obtain the displayed dimension. In particular all components of this stratum have the same dimension.

The following exact identity applies at a generic point:
$$
                        D(v)-p=\operatorname{rank}h_\gamma.              \tag{1}
$$
To prove it, first note that $\gamma$ can be chosen simultaneously of maximal composition rank $r(S)$ for every indecomposable $S$. Only finitely many Hom spaces involved are nonzero, and each rank is maximal on a nonempty Zariski open set. This also maximizes the rank for the direct sum $S=U$, now **fixed** while varying $\gamma$.

For any $\beta:Y\to X[1]$, differentiation of the rank condition for $\gamma+\lambda\beta$ yields
$$
                     \beta\pi\in\gamma\operatorname{Hom}(U,Y).
$$
Indeed a perturbation of a maximum-rank matrix in a linear family maps its kernel into its image to first order, by the minors one size larger in pivot coordinates. Apply this to $\pi$, which lies in the kernel. Consequently the whole image of
$\pi^*:\operatorname{Ext}^1(Y,X)\to\operatorname{Ext}^1(U,X)$
lies in $\gamma\operatorname{Hom}(U,Y)$. Its dimension is $p-l(X)$ by exactness. Restricting along $i$ has kernel exactly this image. The image of $\operatorname{Hom}(U,Y)$ in $\operatorname{Hom}(X,Y)$ is exactly $\{f:f[1]\gamma=0\}$. Consequently
$$
 r(U)=p-l(X)+\operatorname{rank}\bigl(f\mapsto\gamma f
                             \ \text{on}\ \ker(f\mapsto f[1]\gamma)\bigr).
$$
Adding $l(X)+l(Y)$ proves (1).

The generic subset of $P$ is contained in a single smooth stratum component by irreducibility and the finite stratification. Its closure contains $P$. Equality of dimensions is therefore equivalent to equality of closures. Applying normal.md proves the first equivalence. In particular both self-Ext groups zero suffice, without any assumption on $\operatorname{Ext}^1(X,Y)$. This also verifies the stratum-closure step of 37 independently of its direct containment proof.

## The order and the simple block product

Reverse the entire word by first reversing the two internal standard words separately, then interchanging the two reversed blocks. The internal images are $L(X)$ and $L(Y)$. Indeed in decreasing order the normalized fundamental braids are regular on the top line, and the standard word has this simple quotient. The specialized internal reversal identifies it with the corresponding submodule of the reversed block. For the simple quotient see [FH Theorem 3.2, §3.2](https://arxiv.org/pdf/2402.13544#page=18).

Give one reversed block a common variable shift $u$ relative to the other, retaining its internal ratios. The product of the normalized cross-braids restricts on these embedded simples to their normalized braid. This follows by naturality of the universal braid, since both normalizations send the highest vectors to the reversed highest vectors, and the internal inclusions preserve those lines. Thus
$$
       o(L(X),L(Y))\le p,\qquad
       r_{\rm longest}\ne0 \ \Longleftrightarrow\ o(L(X),L(Y))=p .
$$
Indeed the cross composition of individually renormalized braids specializes to the restriction of $(u-1)^p$ times this product, up to units. Equal-letter cross factors are invertible. This specialization computes the same composition of individual leading maps as any generic first-order relative shifting of the letters, up to nonzero constants. It does not require deforming the internal block inclusions through nonresonant parameters.

If nonzero the image is $L(U)$ by normal.md. The word surjects onto the product of the two simple blocks. A nonzero quotient of a finite-length module with simple head has the same simple head. This proves the claim without separately assuming reality of either block.

## Implementation test and limitations

The vanishing test in (1) reduces to forbidden triples. It is equivalent to $r(X)=l(Y)=0$. For each forward pair $x\in X,y\in Y$, form the single-pair rank profile $v^{x,y}$. A third letter $x'=(j,t)\in X$ obstructs exactly when $v^{x,y}_{j,t-1}>0$, and $y'=(j,t)\in Y$ exactly when $v^{x,y}_{j,t+1}>0$. Indeed the two maps in $h_\gamma$ are linear in the independent pair components of $\gamma$, and the Hom spaces split by copies. Testing their identically zero entries can be done one pair at a time. The vanishing depends on actual path compositions and not just on the dimensions of composable Hom spaces. This triple test is for two decreasing blocks.

test_a.py uses a separate description of the $A_n$ mesh in the commuting-square gauge. The Hom spaces have dimension at most one, with nonzero compositions when both segments and the result lie in the allowed rectangle of paths. Ranks of the single-slot matrices are maximum bipartite matching sizes because the allowed entries are independent. The coupled obstruction matrix is separately specialized over the prime field of order $10^9+7$ as a numerical test. Of 8,000 sampled pairs for $n=1,2,3,4,6$, 4,688 have $p>0$. All pass (1), including 1,797 nonrigid pairs with $D=p$. An example in $A_2$ has $X=2[6]+1[3]$, $Y=1[5]+2[0]+2[2]$. Both blocks have internal resonances, both cross counts are one, and the ordered label is $2[0]+2[2]+2[4]+2[6]$. See test_a.log.

For a separate check the script uses [CFM Theorem 6.27 (6.9)–(6.10), p.64](https://arxiv.org/pdf/2609.08781#page=64) on all tested KR pairs of lengths through four with positive cross count. All 4,080 comparisons satisfy the equivalence between order saturation and zero defect. The actual loss differs from the defect in 642 comparisons. For example in $A_1$ take $X=1[0]$, $Y=1[-2]+1[0]+1[2]+1[4]$. Here both loss and defect are one. Instead take $X=1[0]+1[2]+1[4]$, $Y=X$. There are two forward contacts, the KR product is simple and $o=0$, while $D=2$ would be required for saturation. The next file examples.md gives explicit numbers distinguishing the two invariants.
