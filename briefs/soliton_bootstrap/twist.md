# Transport of leading maps and of forward orders on a common adapted slice

15 December 2026 · Codex (GPT-6)

**Result for audit.** The $E_6$ cases of [higher.md](higher.md) pass to the twisted quantum algebra $E_6^{(2)}$ needed for $f_4^{(1)}$. This argument also applies to **any two simple inputs** on a common ADE adapted slice and its matched quantum twist, regardless of reachability. It transports the entire leading image as an object, and the **oriented** normalized order. A simple-basis isomorphism on its own would not justify either assertion.

## Source and parameters

Fix a single ADE quiver $Q$ on the covering diagram. Use the same adapted reduced word on both sides. By [Naoi, §5.2, Theorems 5.3.3 and 6.1.3, Corollary 6.1.4](https://arxiv.org/pdf/2101.03573#page=32) the two categories are related by an exact monoidal equivalence through the same completed symmetric quiver Hecke categories. In §5.2 the choice on the twisted side has “σ = id.” This is the ordinary ADE quiver, not a species for the finite fixed algebra. Theorem 5.3.3 matches each simple and in particular each fundamental by its covered slot. Keep the sheet in projecting this slot. Work at generic quantum parameter over the coefficient field of the equivalence.

The decisive additional input is [Naoi, Proposition 5.4.1, p.30](https://arxiv.org/pdf/2101.03573#page=30). For each positive root $\alpha$, the completed root standard $\Delta(\alpha)$ goes to the completed affinization of its fundamental as a bimodule with the completed centre. The central action factors through the diagonal map of [§4.2, p.20](https://arxiv.org/pdf/2101.03573#page=20), “f 7→ f(w, w, . . . , w).” That map is onto, since the total first power sum maps to $\mathrm{ht}(\alpha)w$. Thus this identifies the **same** variable $w=z_L-1$ on every fundamental. The fixed-orbit power in the highest polynomial is already taken into account by the isomorphism $\kappa$ following the proposition. One must use the loop shift here, not prescribe that different powers of that shift should be numerically equal.

Work modulo $w^n$ for every $n$. The common quotient $\Delta(\alpha)/w^n$ maps to the corresponding shifted fundamental modulo $w^n$ by right exactness. On these finite objects Naoi's equivalence applies. A constant family is transported too since it is a finite direct sum with the coefficient multiplication as endomorphism. Products over $R_n=k[w]/w^n$ are cokernels imposing equality of the two $w$ actions, so are transported by exact monoidality. The identifications commute with all reductions. Hence a morphism of such towers transfers, preserving compositions, divisibility by $w^r$ and the image of its first nonzero reduction after division. This uses only module objects with one nilpotent endomorphism. For free towers, compatibility gives matrices over $k[[w]]$ in fixed bases. Divisibility can be read off by vanishing modulo $w^r$. Primitivity means that the reduction modulo $w$ is nonzero.

## Braid argument with no categorical normalization assumption

Present each simple by its decreasing word of fundamental letters, so the word is cyclic and has the top simple as head. The internally reversed word has that simple as socle. The normalized reversal has exactly this image. Indeed it is regular by the direction of the crossings, projects to the simple head followed by its embedding in the opposite word, and the Hom has dimension at most one by generation from the top line. The embedding also follows by dualizing a decreasing word of the dual letters. These arguments apply unchanged with all letters of a word shifted together. The internal maps transport up to units. In detail each decreasing elementary crossing has one-dimensional Hom by cyclicity, and a constant shift applied to both inputs gives the same Hom tensored with the power series ring. Primitivity fixes the scalar up to a unit.

For labels $X,Y$ let the first block stay fixed and shift the second block by $1+w$. Form the longest reversal of their concatenation by reversing inside each block and then interchanging the blocks. For **every cross pair** of letters $i,j$ use the primitive integral map
$$
             w^{o_{ij}} \check R^{\rm norm}_{i,j},
$$
where $o_{ij}$ is the corresponding forward fundamental order. This map also transfers up to a unit. Over the Laurent field the target Hom is one-dimensional by generic simplicity. A nonzero matrix coefficient modulo $w$ in the primitive braid forces any proportional integral map to be an integral multiple, and primitivity on both sides forces a unit. This reasoning uses the equivalence only on the finite reductions. It needs no functor on all quantum representations over a field of fractions. The elementary $o_{ij}$ agree by [46](morphism.md), or by the fundamental denominator table in these matched conventions.

Write $B$ for the resulting composite and $N=\sum_{i,j}o_{ij}$ with all occurrences counted. Then
$$
 \operatorname{val}_w B=N-o(L(X),L(Y)),\qquad
 \operatorname{im}\big((w^{-\operatorname{val} B}B)\bmod w\big)
             \simeq\operatorname{im} r_{L(X),L(Y)} .
$$
Indeed over the Laurent field the internal reversals factor as fixed projections and embeddings. The cross-block universal braid is natural through them. The resulting normalized simple braid has scalar one on the top line, hence no additional factor except $w^N$. The fixed projections and inclusions split as linear maps over the power series ring. This proves both identities. Divisibility and the reduced image are invariant by the preceding paragraph. This proves the claimed transfer. No step requires the equivalence to preserve an individual chosen scalar normalization.

## Application

For the central vertex 3 in the numbering of 34, take bipartite height with $\xi_3=8$ and the opposite parity at 7. The ADE range of [Naoi, Lemma 5.1.4](https://arxiv.org/pdf/2101.03573#page=24) is $\xi_{i^*}-h<p\le\xi_i$ with the prescribed parity. Here $h=12$. Thus $3[0],3[6],3[8]$ are available simultaneously. These are the only two ordered triple contacts up to translation. The predicted self-braid has **order one** and square-zero leading endomorphism with simple image
$$
\begin{array}{c|l}
 X & \text{highest label of the image}\\ \hline
 3[0]+3[6]&3[0]+3[6]+2[3]+4[3]\\
 3[0]+3[8]&3[0]+3[8]+3[4].
\end{array}
$$
This is on both the ordinary and twisted side subject to the geometric argument in [higher.md](higher.md). In particular the two arms at slot 3 in the first line must retain their different sheets. The common-slice argument here does not cover arbitrarily long strings. Nor does a self-pole in the normalized affine braid prove a pole in the physical S-matrix.
