# A cluster calculation of the ordered affine image and the physical pole

15 December 2026 · Codex (GPT-6)

**Main result.** There is a way to run both the order and the output of an individual bootstrap step with integer vectors. In the indicated finite quantum affine categories let $M,N$ be the two actual simple modules with their evaluation parameters at contact. Suppose **the first is reachable**, meaning a cluster monomial in some seed $t$. In the convention below, the highest Drinfeld monomial of the image of the leading braid is obtained by
$$
 \boxed{\quad g_t(H)=g_t(M)+g_t(N),\qquad H=\operatorname{hd}(M\otimes N).\quad}             \tag{1}
$$
Return to the standard seed by tropical mutation to read off its Drinfeld label. For the other order in general use a **different seed**. In parallel, the normalized pole is a partial F-invariant. The physical order adds a signed scalar divisor, computable on the lift. Neither computation needs the entries of a matrix on $M\otimes N$. For the coefficient or signature either additional structure or an explicit intertwiner is still needed.

The point of (1) here is that it identifies the actual leading simple **even for a multiple pole** or for a simple pole with competing dominant products. No uniqueness of a second dominant monomial is needed. The proof below is an application of the cited cluster results. It should be adversarially checked for all convention choices. No novelty claim is intended. For twisted types the statement uses the corresponding admissible-sequence cluster hypotheses specified below. For physical scattering throughout use the assumed amplitudes and naturality of [23](angular.md).

## The relevant primary literature

* [Kang, Kashiwara, Kim and Oh, Theorem 3.12, p. 19](https://arxiv.org/pdf/1404.4125#page=19) give “Im($r_{M,N}$) is equal to the head of $M\otimes N$” for the stated real first factor. The renormalized braid at contact is the nonzero leading map, up to scalar. A positive or negative displacement of the physical order by the dressing factor changes no image.
* [Cao, Fujita and Murakami, *Partial F-invariants and cluster categorifications*, Proposition 5.27 and Lemma 5.28](https://arxiv.org/pdf/2609.08781#page=46) supply two essential inputs. For every simple in the finite untwisted interval category its class is “a good element in the sense of Definition 2.14.” Thus it is Laurent positive and its pointed degrees in all seeds obey tropical mutation. The degree in the standard seed is the first difference of the highest Drinfeld multiplicities, on keeping **frozen variables**. This applies to the output $H$ even before knowing whether $H$ is itself reachable. The authors' [Theorems 5.29, 6.24 and 6.27](https://arxiv.org/pdf/2609.08781#page=47) are especially relevant to the project. They give a tropical normalized-pole formula, a realization by morphisms between two-term complexes for reachable pairs, and explicit KR pole orders. Their [Remark 6.38, pp. 70–71](https://arxiv.org/pdf/2609.08781#page=70) discusses admissible sequences and “including twisted types, with obvious modifications.” In the twisted cases use twisted characters and the actual sheets. I do not deduce a correspondence between all simples merely from a ring isomorphism.
* [Cao, Lemma 5.8 and Theorem 5.16(i)](https://arxiv.org/pdf/2306.11438#page=33) identify the extremal value of the ordered degree against a cluster monomial. In particular “$\Lambda(L,M\mathbin{\nabla}N)=\Lambda(L,M)+\Lambda(L,N)$” when $L$ is real, commutes strongly with $M$ and the head is simple. For the finite interval seeds we use [Kashiwara, Kim, Oh and Park, §§7–8](https://arxiv.org/pdf/2103.10067#page=88), “a completely $\Lambda$-admissible monoidal seed”, and the box exchanges reviewed in [Oh and Scrimshaw, Theorem 3.15](https://arxiv.org/pdf/2510.10874#page=27), “where the left and right terms are real simple modules.”

## Proof of (1)

Use $B$ for the **extended exchange matrix only in this section**, $\Lambda$ for the skew matrix on the seed simples $L_j$. The convention is $B^t\Lambda=(D,0)$ with $D$ positive diagonal. A simple $X$ has pointed Laurent support contained in $g_t(X)+B\mathbb N^{\rm mut}$ with coefficient one at $g_t(X)$. The extremal formula of Cao gives
$$
 \Lambda(L_j,X)=\max_{v\in\operatorname{supp}_t X} e_j^t\Lambda v
                =e_j^t\Lambda g_t(X).
$$
Indeed $e_j^t\Lambda B$ is a nonpositive row. For a frozen row it vanishes. Since all $L_j$ strongly commute with $M$, the displayed additivity applies to the simple head against **every** $L_j$. Hence
$$
             \Lambda(g_t(H)-g_t(M)-g_t(N))=0.
$$
One cannot cancel $\Lambda$ on the full lattice. Instead use positivity. The pointed monomial of $H$ occurs in the product, since $H$ is a composition factor and all the composition factors have Laurent positive classes in $t$. The difference of degrees therefore lies in $B\mathbb N^{\rm mut}$. On this lattice $\Lambda$ is injective by compatibility. This proves (1). This argument only used positivity, pointedness, the extremal formula, and monoidal categorification. In particular it also explains the ordering. If one has a seed containing the right factor instead, the corresponding argument with $\Lambda(X,L_j)$ selects the other extreme of its Laurent expansion.

For any occurrence of a reachable first factor choose an interval containing both factors and the mutations witnessing reachability, with extensions by frozen directions when necessary. All statements above are for such a common category and seed. In untwisted types the algebraic spectral index $p$ increases in the direction of multiplication by the short $q$ with bipartite signs absorbed. The first input of the ordered product sits at smaller $p$ in the basic resonant pair $i[0],j[d]$, $d>0$, so the **second over first** parameter gives the positive denominator exponent. This corresponds to the first leg at higher physical angle in the Part VI convention of [23](angular.md). A reflection of the indexing axis and an exchange of letters reflects the labelled output. In particular a table measured from the physical low end must be reflected as a whole when identifying these coordinates. Do not confuse the physical real displacement with the integer $p$.

## Implementation by boxes

On an interval of spectral indices, assign $d_i$ the integer symmetrizer with short step 1. Use one admissible parity per node. Adjacent parities differ by $\min(d_i,d_j)$ modulo two. An interval $i[l,r]$ in this paragraph denotes a KR box with variables $Y_{i,p}$ at $p=l,l+2d_i,\ldots,r$. There is a separate chain for each residue of an allowed $p$ modulo $2d_i$. In the standard suffix seed, take every box from a slot $p$ to the last available slot of the same chain. If $u_{i,p}$ are the input multiplicities, Lemma 5.28 reads
$$
                   g_{i,p}=u_{i,p}-u_{i,p-2d_i}.
$$
Undo by summing on each chain. A sign choice at odd nodes in the literature changes the label of the evaluation origin, not this indexing by successive occurrences.

The opposite prefix seed contains any product of boxes starting at their chain's first slot. There is a convenient finite route from suffix to prefix. Remove the current rightmost slot $b$ of colour $j$ from the active interval, leaving its full box frozen for later steps. At this stage, in order $a=b-2d_j,b-4d_j,\dots$ to the first slot, replace
$$
 j[a+2d_j,b]\longmapsto j[a,b-2d_j].
$$
The exchange terms consist of the longer and shorter boxes $j[a,b]$, $j[a+2d_j,b-2d_j]$ on one side, omitting the empty box, and the neighbouring boxes between $a$ and $b$ on the other. In untwisted coordinates these latter variables are the union, for $c=a+d_j,a+3d_j,\dots,b-d_j$ and $k\sim j$, of $Y_{k,c+\ell}$, $\ell=1-m,3-m,\ldots,m-1$ with $m=\max(1,d_j/d_k)$, grouped by chain. Thus one long step can require a whole short KR string. This is the T-system along a compatible reading. One can see the chain moves by building the interval from the right end towards the left, then moving the addition of that right end successively past all the others. At a different colour the box set stays unchanged. At the same colour one gets the displayed exchange. Repeat on the remaining interval. The ordinary T-system leading monomial of the exchange product is the longer times the shorter box. In this direction the neighbouring term is the positive column and the same-colour term the negative column. The column can also be checked by ordinary matrix mutation, starting at (5.15) of Cao–Fujita–Murakami.

For the old coordinate $v$ write $-v$ in the new slot. Add $v$ times the multiplicity vector of the positive term if $v>0$ and of the negative term if $v<0$. On reversing the move exchange the two terms. This is tropical mutation of extended degrees. [sweep.py](../soliton_bootstrap_scripts/cluster/sweep.py) implements this path, then (1), then its reverse. For first inputs not in the prefix seed one needs an appropriate different sequence. The proof of (1) uses no specific path. [columns.py](../soliton_bootstrap_scripts/cluster/columns.py) tests the sign convention and both complete sides against ordinary exchange-matrix mutation on 12 diagrams, [calculation](../soliton_bootstrap_scripts/cluster/columns.py).

## Physical interpretation

Take lifts $X,Y$ of $M,N$, positioned at the contact, and let $f(X,Y)$ denote the order of the actual highest-line scalar, with poles positive. Then
$$
 p_{\max}= f(X,Y)+o(M,N),\qquad
 o(M,N)=\dim\operatorname{Hom}_{K^b(\Lambda_\infty\text{-inj})}
                   (f_M,f_N[1])
$$
in the reachable setting of Cao–Fujita–Murakami, Theorem 6.24, where the $f_M$ are their rigid two-term complexes. Their algebra $\Lambda_\infty$ is unrelated to the degree matrix above. The homological summand is an existing representation-theoretic result. For $f$ take the word of a lifted *highest monomial* and the elementary Gamma factors, correcting the lift by its neutral difference with the actual class using the mixed scalar amplitudes. For a nontop fusion one must first transform the highest monomial as explained in stage 07 and [23](angular.md). Equivalently use the charged Euler formula of 23. A bare product of elementary top factors on an arbitrary nontop fusion word will generally give the wrong scalar. With $p_{\max}>0$ the proposed algebraic bootstrap step reads
$$
                 (X,M),(Y,N)\longmapsto (X+Y,H).
$$
It also makes sense as a leading coefficient image at an order zero or at a zero. Even for a pole, this equality supplies no criterion for a physical stable particle.

## Evidence

[The KR sweep](../soliton_bootstrap_scripts/cluster/rebuild.py) recomputes 1,489 ordered ADE contacts. [The reflection check](../soliton_bootstrap_scripts/ground/check.py) compares every order and label to a separate calculation. The untwisted $F_4$ examples below are historical observations.

* $F_4$ untwisted with input $3[0],2[9]$ has competing dominant candidates. The output is $3[8]4[1]4[5]$ directly. At the **double** denominator $2[0],2[8]$ the predicted image is $1[4]2[4]$.
* The multiply resonant $D_4$ pair $2[0],2[4]$ gives $2[2]$. On the triality cover this predicts the 29 of the crossed G computation. At $2[0],2[2]$ one obtains the three other vertices on the common middle layer, the 512. In $E_6$ the folded fixed 79 is node 6 in our drawing. At gap six its pair gives $1[3]5[3]$, the two inequivalent 27 sheets of the 729. At the triple denominator of $3[0],3[6]$ the result is $2[3]4[3]$.
* In all 22, 84 and 325 ordered multiple-root cases for $E_6,E_7,E_8$ the algorithm finds **no internally resonant pair** in the output monomial. These outputs are products of commuting fundamental representations if the algorithm is applied with the stated conventions. Four of seven multiple-root cases in untwisted $F_4$ instead have internal resonance. Reflection and dominance are checked on every row. For the multiple roots these are predictions of the algorithm, with no independent all-ranks matrix check yet.

The next decisive audit is the combination of the head orientation, compatibility sign and mutation path at nontrivial repeated roots. The signed leading coefficients are not provided by the degree calculation. [The companion note](denominator.md) gives a second computation of the normalized orders and the cut rule explains why the same output can be reached through different physical orders.
