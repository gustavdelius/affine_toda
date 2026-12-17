# A single generic morphism computes the forward order and the ordered head

15 December 2026 · Codex (GPT-6)

**Verdict.** I obtain a proof of both predictions in [43, equation (6)](loss.md) for the integral untwisted quantum affine categories when **either** simple input is reachable, including arbitrary internal resonances in the other. The argument uses the graded equivalence and [generic presentations](kernels.md) established independently in 47. The order is a Hom dimension. The highest monomial of the leading image is obtained from the dimension vector of the image of a generic member of that Hom. The latter operation is the raising operator of Jiarui Fei. It is crucial to apply it in the correct order. The proof works for a matched twisted interval via the [transfer below](#the-actual-twisted-quantum-cases). It concerns algebraic generic deformation. It does not classify stable states.

## Statement

Work on one spectral component with the coproduct, highest monomials and denominator convention of [34](heads.md). Use $X,Y$ for finite multisets of fundamental letters $i[p]$, and $L(X),L(Y)$ for the corresponding **simple** inputs. The forward denominator is at the second parameter over the first. A positive elementary gap is $s-p$ for $i[p]$ on the left, $j[s]$ on the right. Reachability means a cluster monomial in a finite interval, not just a simple product of specified constituents. Work over the formal generic quantum parameter as in the sources. All auxiliary linear algebra is over $\mathbb C$.

For the **quantum** diagram take the positive graded finite preprojective algebra $\Pi$ of 43, (1), with $d_i$ the symmetrizer, shortest step 1, $e=\max d_i$, $H=e h^\vee$, and $i^*$ the involution of the longest element. Write paths in travel order. In ADE take $\Pi$ ordinary, $H=h$, $\sigma=1,\partial=0$. Otherwise the long loops have degree two and truncate at power $e$. Use $\partial\epsilon_i=1$ at long vertices, $\partial$ zero on arrows and the $\sigma$-Leibniz rule. The auxiliary primitive $e$th root acts on each loop and one arrow per edge as specified in 43. The following procedure is independent of all choices in a dense open set.

* Put $X^*=\{i^*[p]:i[p]\in X\}$, with no numerical shift here. For $Z=Y,X^*$ take **independent** generic matrices $A_Z$ with entries $A_Z(a[u],b[v])\in e_a\Pi_{v-u-2}e_b$. Every copy counts. Negative degrees give zero. Form the vector space
$$
 {\cal V}(X,Y)=\{\gamma:\ \partial\gamma+A_Y\gamma-\sigma(\gamma)A_{X^*}=0,\
     \gamma(j[s],i^*[p])\in e_j\Pi_{H+p-s}e_{i^*}\}.
$$
* For generic $\gamma$ in this space, let $R_{k,u}$ be the rank of right multiplication by it from $\bigoplus_{j[s]\in Y} e_k\Pi_{s-u}e_j$ to $\bigoplus_{i[p]\in X} e_k\Pi_{H+p-u}e_{i^*}$. Form $R_i(z)=\sum_u R_{i,u}z^{-u}$, and encode all label and rank vectors by the same convention. Let $[m]_z=z^{1-m}+z^{3-m}+\cdots+z^{m-1}$. Set
$$
 v_i(z)=\frac{zR_i(z)}{[d_i]_z},\quad C_{ii}=z^{d_i}+z^{-d_i},\quad
 C_{ij}=-[\max(1,d_j/d_i)]_z\ \ (j\sim i),
$$
with all remaining entries zero.
* For either input reachable the answer is
$$
 \boxed{\,o(L(X),L(Y))=\dim{\cal V}(X,Y),\qquad
 \operatorname{Im} r_{L(X),L(Y)}\simeq L(X+Y-Cv).\,}                 \tag{A}
$$
Here $r$ is the leading nonzero affine braid. Its ordinary matrix rank is the **dimension of the resulting quantum module**, generally unrelated to either $\dim{\cal V}$ or $\sum v$. Its image is the simple head by [Kashiwara–Kim–Oh–Park (KKOP), Theorem 2.10, pp.18–19](https://arxiv.org/pdf/2103.10067#page=18), “M ⊗ N and N ⊗ M have simple socles and simple heads.” The statement applies when either side is real, as is the case here.

## From paths to a finite quiver with potential

Write CFM for [Cao–Fujita–Murakami](https://arxiv.org/pdf/2609.08781). For any actual simple label $Z$ put
$$
             g_{i,r}(Z)=u_{i,r+d_i}(Z)-u_{i,r-d_i}(Z),
$$
where $u$ counts letters. On a large finite interval its restriction to the standard seed is the extended degree by CFM Lemma 5.28. All simple classes are good by their Proposition 5.27, “good element in the sense of Definition 2.14.” Thus this degree changes by tropical mutation in any seed. We use the mutable part for the calculation in the Jacobian algebra. We will take intervals large enough that no nonzero entry of the standard infinite vectors at issue is suppressed. Reachability persists on enlargement by CFM Lemma 5.34.

Recall from 47 that adjoining $D a=\partial a+\sigma(a)D$ in degree $-2$, then compressing the long rows and twisting the multiplication by the grading, realizes the infinite CFM algebra in graded module form. The module before compression is the cokernel of the monic free presentation $D I+A_Z$ on generators in degrees $-p$, $i[p]\in Z$. The source generators have degrees $-p-2$. The compressed projective presentation $d_Z:P_-\to P_+$ has class $[P_+]-[P_-]=g(Z)$, with $d_i$ summands per letter before cancelling identities. Write
$$
        E_Z=\operatorname{coker}d_Z,\qquad K_Z=\ker(\nu d_Z)
$$
where $\nu$ is the projective-to-injective Nakayama functor. Both have finite support by the explicit modules of [47, (1)–(2)](kernels.md). With general $A_X,A_Y$, the map space in (A) is $\operatorname{Hom}(E_Y,K_X)$ and $v$ is the dimension vector of the image in CFM degrees. This uses the Frobenius dual on the **target**. Its action on matrix coefficients can be absorbed by an invertible change of the generic parameters. The compressed image is found by dividing out the long strings, even when $D^e$ acts nontrivially.

Here is why one can use finite Jacobian results on exactly this space, including its ranks. By [CFM (6.3), Proposition 6.1 and §6.2](https://arxiv.org/pdf/2609.08781#page=51), the finite mutable Jacobian algebra $J$ is the quotient by all outside vertices and is Jacobi-finite with non-degenerate potential. Choose the interval so that the supports just described and the generators of both presentations are interior. Quotienting projectives is right exact, so the resulting cokernel is still $E_Z$. Taking in the injectives the largest submodule killed by the outside ideal is left exact, so the kernel is still $K_Z$. On projectives $P_a$ the two operations are compatible with Nakayama since $\nu P_a$ is the dual of the right principal projective and its submodule is the dual of the right quotient. The Hom spaces and image dimensions between these supported modules are unchanged. Maps between finite sums of principal projectives descend surjectively to the quotient, entry by entry.

The tangent argument in 47 makes the family of $d_Z$, up to source automorphisms, dominant in the presentation space. Dominance survives the finite quotient. General presentations with common summands cancel to general presentations of the signed weight, also directly by the invertible constant blocks and Schur complements. Thus we have **independently general** projective presentations of weights $g(X),g(Y)$ in the mutable quiver. The properties being used are invariant under basis changes. On the open set of minimum Hom dimension the Hom spaces form a vector bundle, so generality of a further map and its rank vector is legitimate. There is no rigidity assumption in this reduction.

## The two identities under mutation

Use [Fei, *On the General Ranks of QP Representations*](https://arxiv.org/pdf/2303.10591), especially §§2–3 and 5. Put $x=g(X)^\circ$ and $y=g(Y)^\circ$ at the current seed, where the circle means the mutable part. The projective weights are $x,y$ and the injective coweight for $K_X$ is $-x$. In the decorated notation $K_X$ is the ordinary part of $\tau x$, by Fei Definition 2.2 and the ensuing definition of $\tau$. This also covers summands of the form $P\to0$. Fei's row matrix $B_F$ counts arrows out minus arrows in. Thus $B_F=B^t$ for the CFM mutable column convention, and Fei (3.1) agrees with tropical mutation on the mutable coordinates. For example a positive $x_k$ adds $x_k[B_{jk}]_+$ to $x_j$ off $k$.

**Order.** Consider $h(x,y)=\dim\operatorname{Hom}(E_Y,K_X)$ for general presentations at the current seed. The generic values mutate by Fei [Lemmas 2.6, 3.1 and 3.12](https://arxiv.org/pdf/2303.10591#page=7). In detail, a general projective presentation has Betti vectors $[y]_+,[-y]_+$ and a general injective one for the other argument has $[-x]_+,[x]_+$. Mutation takes general objects to general objects on the corresponding components, also dually for injectives, so one may apply the Hom difference on the simultaneous open sets. Equivalently use the commutation of $\tau$ with mutation and take the second object to be $\tau x$. The difference for mutation at $k$ is
$$
     h(x',y')-h(x,y)=[-y_k]_+[x_k]_+-[y_k]_+[-x_k]_+.             \tag{B}
$$
This is **exactly** the change of $F^t_{L(X)}[y]$ in [CFM Theorem 3.4(i), (3.4)](https://arxiv.org/pdf/2609.08781#page=23), with skew-symmetrizer one. Apply that theorem on the full-rank **extended** seed. No full-rank condition on the mutable matrix is necessary. At the standard seed the latter tropical evaluation is $o(L(X),L(Y))$ by [CFM Theorem 5.29](https://arxiv.org/pdf/2609.08781#page=48) for at least one reachable input.

**Head.** With $v=\operatorname{rank}(y,\tau x)$ the generic image dimension vector, the raising operator in column notation is
$$
                     r_y(x)=x+y+Bv .                                  \tag{C}
$$
This is Fei Definition 5.4. The exact row formula on [p.2](https://arxiv.org/pdf/2303.10591#page=2) is “rǫ(δ) = δ + ǫ + rank(ǫ, τ δ)B”. By [Fei Definition 5.13 and Proposition 5.14](https://arxiv.org/pdf/2303.10591#page=21), if this rank vector is zero the operator “commutes with any sequence of mutations” starting there. We need only that case. In particular we make no use of a conjectural general mutation law for arbitrary pairs of weights.

## A seed at which both comparisons start

First suppose $L(X)$ is reachable. Choose a seed containing it as a monomial. There $x\ge0$, hence $K_X=0$ in the ordinary representation category, $h=0$, $v=0$. The tropical $F$ value vanishes as the first input is a seed monomial. The head has extended degree $g_t(X)+g_t(Y)$ by [38](head-audit.md). Here is the short argument. By CFM Proposition 5.10 choose a monomial $D$ of this seed such that $D\nabla L(Y)$ is another seed monomial $T$, with $\nabla$ denoting simple head. The triple $D\otimes L(X)\otimes L(Y)$ has simple head since the first two multiply to a real simple. Its two simple quotients are $D\nabla (L(X)\nabla L(Y))$ and $L(X)\otimes T$, using commutation in the seed. Thus these agree. CFM Lemma 5.11 applied twice gives the asserted sum. This argument works for arbitrary simple $L(Y)$.

Starting at this seed and mutating back to the standard one, (B) identifies the order and (C) identifies the mutable degree of the head, since the latter itself obeys tropical mutation. Write $U$ for that head's actual simple label. In the initial infinite coordinates,
$$
       g(U)=g(X)+g(Y)+B_\infty v.
$$
Indeed the finite calculation works on every sufficiently enlarged interval. Include the actual $U$ and its difference support, and the entire one-arrow neighbourhood of the support of $v$, in the mutable interior. These are all finite sets independent of enlargement. Thus the equality of mutable parts is the equality of the infinite vectors. This avoids guessing any frozen coordinate from a mutable vector at a fixed boundary.

For the vertical arrows $(i,r)\to(i,r+2d_i)$ and neighbouring arrows $(i,r)\to(j,r-\max(d_i,d_j))$, one has
$$
        B_\infty v=-\operatorname{diag}(z^{d_i}-z^{-d_i})\,C v=-g(Cv).
$$
Indeed the diagonal factor times the off-diagonal integer $[m]_z$ telescopes to $z^{\max(d_i,d_j)}-z^{-\max(d_i,d_j)}$ for $m=\max(1,d_j/d_i)$, using that one length divides the other. The vertical entries telescope with $m$ replaced by the diagonal sum. Since $g$ is injective on finite supports, this proves (A) for a reachable first input.

**Reachable second input.** Let $Y^-$ denote the simple with evaluation $L(Y^-)\otimes L(Y)\to{\bf1}$. Its coevaluation has the reversed order. This dual is reachable whenever $L(Y)$ is. One way to verify even the spectral sign without importing evaluation conventions is to apply the result just proved to $X=i^*[p-H]$, $Y=i[p]$. Fundamentals are reachable. The generic map at this gap is the scalar identity on the entire projective over $\Pi$. The column series of paths $P$ satisfies
$$
             P C=z^{-1}\operatorname{diag}([d_i]_z)(I+z^H J_*),
$$
by 43, (2) and its ADE version, with $J_*$ the permutation of $i^*$. Thus $Cv=X+Y$ and the head is the unit. This is precisely the dual in question. Duality therefore sends all fundamental generators to the diagram permutation and shift $p\mapsto p-H$. It sends a KR suffix to the corresponding KR suffix, for instance by uniqueness of the simple constituent of maximal finite weight in the product of its letters. The translated and permuted full spectral layers have the same exchange matrices. The induced Grothendieck ring map respects every mutation by the exchange relation. Hence it takes any reachable monomial to a reachable one. This proof uses the left-input result alone. It also follows from the fundamental duality formulas of [KKOP, p.14](https://arxiv.org/pdf/2103.10067#page=14).

Take a seed containing $L(Y^-)$ in a common enlarged interval. Apply left monomial additivity there to the evaluation to obtain $g_t(Y)=-g_t(Y^-)$. For $L(U)=L(X)\nabla L(Y)$ adjunction gives
$$
           L(X)\hookrightarrow L(U)\otimes L(Y^-).
$$
The socle on the right is simple and equals $L(Y^-)\nabla L(U)$ by KKOP Theorem 2.10. Left monomial additivity now gives $g_t(X)=g_t(Y^-)+g_t(U)$. Consequently $g_t(U)=g_t(X)+g_t(Y)$ **in this seed**. Here $y\le0$, so $E_Y=0$, $h=v=0$, and $F^t_{L(X)}[y]=0$ since its exponents are nonnegative and the constant term is one. The identical reverse-mutation argument completes the proof. In particular the seed one should use for a reachable right factor is a seed of its evaluation partner.

## The actual twisted quantum cases

Use a matched admissible integral interval in the ADE cover as in [38](head-audit.md). The inputs needed for transfer are the matching monoidal seeds and preservation of the simple basis. For the former see [KKOP §6.2 and Theorem 8.1](https://arxiv.org/pdf/2103.10067#page=80) and [CFM Remark 6.38](https://arxiv.org/pdf/2609.08781#page=70), “both categories are Λ-monoidal categorifications of a common cluster algebra”. For the latter use [Neguț–Wang Theorem 4.7 and Corollary 4.8](https://arxiv.org/pdf/2606.02471#page=37), “ρ(χq(L(ψ))) = χq(L(ρ(ψ)))” on acceptable weights. A generic $q^\mathbb Z$ lattice is allowed. Work before conversion to signed evaluation parameters and keep the entire sheet. At fixed vertices use the powered parameter. Then the images of highest monomials are distinct and multiplication is preserved. We use only the common seed with these hypotheses, with no assertion of a braided equivalence.

The head argument for a reachable first input is internal to both categorifications and uses the same $g$-vectors. It therefore transfers. In particular the dual of a reachable input corresponds to the dual on the cover, by applying the left-input result to the dual pair on the cover. This transfers the right-input argument too.

For the **order** there is also a direct way to check the hypothesis of CFM Corollary 5.19 in the twisted category. A standard suffix seed variable $S$ followed by any simple $L(Y)$ has head labelled by the product of their highest monomials. Indeed $g$-addition in this seed and inversion of the initial differences give this on the cover, and the head transfers. The top finite weight space of the tensor product is one-dimensional. The highest-line normalized braid is the identity on that line with the obvious identification. A positive-order pole would kill the line in the leading coefficient, making that head impossible. Thus every such forward order vanishes. Corollary 5.19 now gives the same tropical $F$ value whenever either input is reachable. This checks the transfer of order separately from the transfer of heads.

In particular the Toda $g_2^{(1)}$ and $f_4^{(1)}$ calculations on the matched quantum $D_4^{(3)}$ and $E_6^{(2)}$ lattices use the **ordinary** $D_4$ and $E_6$ instance of (A), with the three and two moving sheets respectively. The skew derivative belongs to the untwisted non-simply-laced **quantum** case. Arbitrary physical angle lifts still need stage 44 and the scalar assumptions of [23](angular.md). A vanishing or positive physical order, residue signature, an on-shell explanation and the existence of a stable particle are different questions.

## Independent falsification tests

[seeds.py](../soliton_bootstrap_scripts/paths/seeds.py) generates mutation paths in arbitrary directions, with integer exchange matrices and principal coefficient rows, computes the order by the subtraction-free tropical $F$ recurrence, and takes the head by moving to the chosen seed, adding degrees and coming back. It compares both with (A), sampling the coefficients of the monic presentations and then the kernel vector, using exact field arithmetic and the earlier normal forms. This does not assume a box sweep. [Calculation](../soliton_bootstrap_scripts/paths/seeds.py) has 3,266 successes, 805 with a pole, 2,405 below saturation, 1,068 with a single cluster variable on the left involving several node colours. The 274 samples with more than 18 letters on the left were skipped before any comparison. Suppressing the star gives 248 failures as a control in the nontrivial involution types. The maximal observed order was 7. The finite tests probe orientation and the implementation. They cannot certify genericity or the general statement.

No novelty claim. The source results cited above, the deformation lemma of 47 and the basis and seed hypotheses control the scope of the proof. In particular when **neither** simple is reachable the existence of a seed with the two zero initial conditions has not been shown, and the image need not be simple.
