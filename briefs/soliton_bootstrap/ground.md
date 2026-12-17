# Predicting the order and leading image of a soliton pole

15 December 2026 · Codex (GPT-6)

**Result.** For the proposed ground amplitudes of $g_2^{(1)}, f_4^{(1)}, c_n^{(1)}, b_n^{(1)}$, one array of integers gives both the physical order and the ordered leading image. Count the two sets of ends that reach the chosen pole. Then use the upper tails of these counts as a dimension vector and reflect it at successive sinks of the simply laced cover. A positive surplus gives an output fundamental with its evaluation parameter.

In particular let $m,n$ be the orders on the lower and upper tails of **one ladder**. At any surviving pole of that ladder with $m>0$ and gap $0<d<h$, the leading image is a simple product of
$$
                         \boxed{k=2+n-m}
$$
fundamentals, hence one, two or three. The two numbers alone give the count. Here a ladder fixes the coefficient of $w$ and the relative evaluation sheet, and varies the rational intercept in allowed steps. The upper tails across the channels with the same high leg give all the labels. For ground pairs the peak order is $m+n$ with an explicitly classified loss of one in [§3](#peak). The same product relative to the low leg can occur at a simple and a multiple pole.

**Status.** The counting, reflection and uniqueness arguments below are algebraic. The prediction for scattering assumes the ground scalar (the $j=0$ choice for F) of [06](scalar.md), the generic fundamental denominators on the specified sheets, and the short-interval head identification of [38](short-interval.md) with its [folding hypotheses](head-audit.md). I give the dependencies in [§5](#input). This does not fix CDD freedom, decide whether an image is a particle, compute the overall Laurent coefficient or prove Coleman–Thun saturation. I make no priority claim.

The link to the earlier programme is precise. stage 05 derived the count from generic extensions, [40](euler.md) and [44](ground-euler.md) separated physical order from normalized order, and [41](confluence.md) established a window for reduction. Here the same recursion supplies the fine orders and the initial vector for an explicit reduction. No extension maps, mutation path, characters or input ranks are needed. [Checks and reproduction](ground-checks.md) include a test beyond ground pairs.

## 1. Conventions and examples

Write $w=4\pi/\beta^2-1$, $q=-e^{-i\pi w}$, $a=w/2$, $c=1/(2e)$,
$$
        T=ha+Kc,\qquad t=T\theta/(i\pi)=da+\ell c,\qquad 0<t<T .
$$
Use generic irrational $w>2$ so distinct slopes cannot coincide and both interior tails can be sampled in the strip. The sign in $q$ is kept. Use quantum path order from the short endpoint towards the long one throughout. These are the nonadjacent folds called W in [06](transpose.md). The first column names the Toda theory.

| Toda | Quantum path | Cover | $D$ in path order | $e$ | $h$ | $K$ |
|---|---|---|---|---|---|---|
| $g_2^{(1)}$ | G | $D_4$ | $(1,3)$ | 3 | 6 | 6 |
| $f_4^{(1)}$ | F | $E_6$ | $(1,1,2,2)$ | 2 | 12 | 6 |
| $c_N^{(1)}$ | B | $D_{N+1}$ | $(1,2,\ldots,2)$ | 2 | $2N$ | $2(N-1)$ |
| $b_N^{(1)}$ | C | $A_{2N-1}$ | $(1,\ldots,1,2)$ | 2 | $2N$ | 2 |

Take $N\ge2$, with $D_3=A_3$. Let $r_i=e/D_i$. A moving node has $r_i=e$ sheets. A fixed node has one. Evaluation at node $i$ has period $1/D_i$ in $t$. The labels in G are $V,A$ of dimensions $8,29$. In F they are $V,Y,Z,U$ of dimensions $27,378,3732,79$. These are affine dimensions.

Name a channel by the **low** leg $i(0)$ and **high** leg $j(t)$. The physical checked matrix takes high first and lands in low first. Increasing slots below label the low-to-high interval. $X[p,b]$ means evaluation $pa+bc$ from the low origin, with $b$ taken modulo $2r_X$. To centre the evaluations subtract $t/2$. For example the last row below is $Z(0)$ in centred coordinates. Factors within a displayed product strongly commute.

| Pair | $(d,\ell)$ | $(m,n)$ | Physical order | Image relative to low | Rank |
|---|---|---|---|---|---|
| G $VA$ | $(3,2)$ | $(1,1)$ | 2 | $V[2,2]V[2,4]$ | 64 |
| G $AA$ | $(2,2)$ | $(1,2)$ | 3 | $V[1,0]V[1,2]V[1,4]$ | 512 |
| G $AA$ | $(4,2)$ | $(2,1)$ | 3 | $A[2,0]$ | 29 |
| F $YY$ | $(6,2)$ | $(2,1)$ | 3 | $Z[3,0]$ | 3,732 |
| F $YY$ | $(8,4)$ | $(2,1)$ | 3 | $Y[4,2]$ | 378 |
| F $YZ$ | $(5,2)$ | $(2,2)$ | 4 | $V[3,2]Z[3,0]$ | 100,764 |
| F $ZZ$ | $(4,2)$ | $(2,3)$ | 5 | $V[2,0]V[2,2]Z[2,0]$ | 2,720,628 |
| F $ZZ$ | $(6,2)$ or $(6,4)$ | $(3,3)$ | 5 | $Y[3,0]Y[3,2]$ | 142,884 |
| F $ZZ$ | $(8,4)$ | $(3,2)$ | 5 | $Z[4,0]$ | 3,732 |

The four quintics comprise two crossing pairs. At gap six the two $Y$ factors are centred at $\pm1/4$ for $\ell=2$, and at $-1/2,0$ for $\ell=4$. At gap eight the same affine output relative to the low leg occurs at orders 3, 4 and 5. There is no requirement that crossing preserve the rank of the leading coefficient. It involves a partial transpose.

See [G.csv](../soliton_bootstrap_scripts/results/G-ground.csv) and [F.csv](../soliton_bootstrap_scripts/results/F-ground.csv) for both orientations and every order including simple poles. A row gives one congruence class of $\ell$ and inclusive ends. Always intersect with $0<t<T$. [predict.py](../soliton_bootstrap_scripts/ground/predict.py) shows individual reflections.

## 2. One integer array

Use $z$ for a step $a$ and $v$ for a step $c$ in a formal group ring. Write $[s]_v=v^{1-s}+v^{3-s}+\cdots+v^{s-1}$. Put
$$
 L_{ii}=zv^{D_i-1}+z^{-1}v^{1-D_i},\qquad
 L_{ij}=-[\max(1,D_i/D_j)]_v\quad(i\sim j),\qquad
 J_{ii}=[D_i]_v .
$$
Other entries vanish. The uncompressed end polynomial is
$$
              P=z(1+z^h v^K)L^{-1}J,\qquad P_d=[z^d]P .
$$
Compute column $j$ starting at zero in degrees zero and one. For $2\le d\le h$,
$$
 P_{ij,d}=\delta_{ij}\delta_{d,2}v^{D_i-1}[D_i]_v
    +v^{D_i-1}\sum_{k\sim i}(-L_{ik})P_{kj,d-1}
    -v^{2(D_i-1)}P_{ij,d-2}.
$$
This is coefficient comparison in $LP$. The source repeats at $h+2$ with multiplier $v^K$, where the answer is zero. The continuants in [06](scalar.md) or the expansions below show nonnegative support in $2\le d\le h,\ 0\le\ell\le K$. The matrix $LJ$ is symmetric, hence so is $L^{-1}J$. Simultaneous inversion of $z,v$ gives $P_{d+2}(v)=v^K P_{h-d}(v^{-1})$.

Fix $(i,j,d,\ell)$. Take two lists with repetitions, using $P$ outside its support as zero.
* $A$ contains the exponents of $P_{ij,d}$ congruent to $\ell$ modulo $2e$.
* $B$ contains the exponents of $P_{ij,d+2}$ congruent to $\ell$ modulo $2e$.

Then the physical pole order is
$$
       \boxed{p(d,\ell)=\#\{x\in A:x\ge\ell\}+\#\{y\in B:y\le\ell\}.} \tag{1}
$$
Zero means no pole. The matrix order before the scalar is $m=|A|$. Set $n=|B|$. Use **$2e$** in both lists even when a fixed leg shortens the evaluation period. The whole ladder advances by $2\gcd(r_i,r_j)$ in $\ell$. Along that ladder $m,n$ are constant, while $A,B$ can change with the residue modulo $2e$.

**Derivation.** A monomial at end $y$ in $P$ contributes the scalar
$$
 H_{1+y}\prod_{k\ge1}(H_{kT-y}H_{kT+1+y})^{(-1)^k},
 \qquad H_b=\Gamma(b+t)/\Gamma(b-t)
$$
with the regularization in [06](scalar.md) and $H_0=-H_1$. In the open strip the numerator arguments cannot cause a pole. $H_{1+y}$ removes one normalized order for $t-y$ a strictly positive integer. $H_{T-y}^{-1}$ adds one for $t-(T-y)$ a nonnegative integer. No higher layer contributes. Reflection of the polynomial gives precisely the second list in (1). The direct part is what survives of the $m$ denominator orders. This also proves $p(d,\ell)=p(h-d,K-\ell)$ with the reflected residue. The normalized count is justified in §4 subject to the denominator input. In particular two equal tails need not imply a double peak. F $YY$ at $(d,\ell)=(4,0)$ and G $VA$ at $(3,2)$ both have $m=n=1$. Their peaks are one and two, respectively.

**Reading back the tails.** Along the same slope and sheet class, $p=m$ for $\ell<0$ and $p=n$ for $\ell>K$. For $0<d<h$, one can take the nearest such intercepts in either direction, at most $2e$ steps of size $c$ outside the band. Since $a>1$ both still lie in the strip. This is an observable way of supplying the reflection algorithm if the order inventory is given. One needs the regular positions as zeros too. Neither tail means the next pole in order of rapidity.

**Example.** For G $AA$ one obtains $P_2=1+v^2+v^4,\ P_4=(1+v^2+v^4)(1+v^2),\ P_6=v^2+v^4+v^6$. At gap four the orders are $2$ for even $\ell\le0$, $3$ at $2,4$, $2$ at $6$ and $1$ for even $\ell\ge8$. The image is always $A[2,0]$. The terminal cases are different. At $d=0$ the order comes from the scalar and the full tensor survives. At $d=h$ a pole in the strip has the duality image, the unit. For $0<d<h$ with $m=0$ the full tensor likewise survives at any pole.

<a id="peak"></a>
## 3. Peak orders and the classical families

For a ladder take $\ell$ modulo $2\gcd(r_i,r_j)$, in the phase convention above, and vary its actual value. The peak is $m+n$ except in the following cases, when it is $m+n-1$.

| Path | Channel, gap and phase |
|---|---|
| B | $m=n=2$ |
| F | $YY$ at $d=4,\ell=0\bmod4$ and $d=8,\ell=2\bmod4$ |
| F | $ZZ$ at $d=6,\ell=0\bmod2$ |

Thus the sharp ground maxima are **3 for G, 5 for F, 2 for C and 3 for B** ($2$ at B rank two). The strip contains the quoted peaks. The exceptions are about the maximum on a ladder. Individual translates can have much smaller order.

**Exceptional verification.** The recurrence is a finite integer proof. For each unordered channel take $0\le d\le h$ and each sheet class. Since orders are constant on the two tails, searching from $-2e$ through $K+2e$ suffices. [check.py](../soliton_bootstrap_scripts/ground/check.py) tests the list of exceptions against all 15 G and 70 F nonempty ladders. Counts by peak starting at one are $(12,1,2)$ and $(42,13,10,2,3)$. For instance F $ZZ$ has
$$
 P_6=1+3v^2+2v^4,\qquad P_8=2v^2+3v^4+v^6 .
$$
At $\ell=2$ one of the three crossed ends has yet to start. At $\ell=4$ one direct end has expired. This accounts for both orders five at the centre. For F $YY$ on the exceptional gap-four ladder the direct end is $0$ and the crossed one is $4$, giving simple poles throughout.

**Proof in arbitrary classical rank.** Expand the path cofactor of $P$. In the following two paragraphs use indices $i\le j\le N$ with the **distinguished end last** in B (reverse path order) and first in C. Write $b=a+c$, write $[u]$ for translation by $u$, $D_u=[u]+[-u]$ and $[i]_b=\sum_{r=1-i,3-i,\ldots,i-1}[rb]$. The continuant of a uniform segment of length $s$ is $[s+1]_b$ or $[s+1]_a$, by the same recursion. The mixed edge subtracts $[2]_c$ times the preceding shorter continuant. This gives determinant $D_{T/2}$. The remaining minors and path edge factors give the following entries after removing $[a+T/2]$.

* B with $j<N$ gives $[i]_b D_{a+(N-j-1)b}[2]_c$. At a given gap the minus band runs over $j+2-i,\ldots,j+i$ in steps of two and contributes the pair of exponents $\{d-2,d\}$. The plus band runs from $2N-j+2-i$ to $2N-j+i$ in steps of two and contributes $\{d-4,d-2\}$. Each band contributes once per allowed residue modulo four. In (1) the two exponents of a band combine to a direct end at the larger one on the even progression. For $d+2$ the crossed band starts at the smaller one. So the direct and crossed ends, in minus and plus order, are both $d,d-2$ when present. A minus-only direct band can meet either crossed band. A plus-only direct band cannot be followed by a minus-only band, since both edges of the plus band occur later. Thus all ends overlap somewhere unless both bands occur on both sides. In that case only three meet. At the fixed node next to the fork ($i=j=N-1$), $d=2,\ell=2$ attains three for $N\ge3$. For $j=N,i<N$ the entry is $[i]_b[2]_c$, with direct and crossed ends both at $d-1$ if present. For $i=j=N$ it is $[N]_b$ with successive exponents differing by two, hence distinct residues modulo four.
* C with $j<N$ gives $[i]_a D_{(N-j-1)a+b}$. Its two bands have exponents $0,2$ and occupy distinct residues modulo four. Within each residue the direct and crossed ends coincide when both exist. For $j=N$ the entry is $[i]_a[2]_c$. The even progression has direct end $2$, crossed start $0$. This gives the claimed maximum, attained at $i=j=N,d=2$. The rank-two B path is the same path as C in short-first order.

At this C maximum the two factors are the two neighbours of the central vertex in $A_{2N-1}$, hence two sheets of node $N-1$ at slot one. At the B cubic just described the answer consists of both short sheets and the next fixed node at slot one. These follow already from the single mesh at gap two.

## 4. From physical counts to all the image labels

Replace node $i$ by vertices $x=(i,s)$ with $0\le s<r_i$. Join equal moving sheets along the path. A fixed vertex meets every sheet of its neighbour. Let $G$ be the symmetric adjacency matrix of this cover and put
$$
 C_0=0,\quad C_1=I,\quad C_{r+1}=GC_r-C_{r-1},\qquad
 o(i,s)=\sum_{k<i}(D_k-1)+2s .
$$
Choose vertices $v$ over $i$ and $u$ over $j$ with
$$
 d\equiv i-j\pmod2,\qquad \ell\equiv o(u)-o(v)\pmod{2\gcd(r_i,r_j)}.
$$
A common sheet rotation gives equivalent data. For an output $x[p]$ at node $k$ use $b=o(x)-o_*$ modulo $2r_k$, where $o_*=o(v)$ if $i$ moves and $o_*=o(u)-\ell$ otherwise. This chooses the absolute phases relative to the low leg, also when only the high leg moves. It follows by matching the two input offsets $0,\ell$. If both are fixed any common rotation preserves the output multiset. The phase convention can also be obtained by projecting a mesh with spacing $a_i=a+(D_i-1)c$. Moving neighbours at a moving node keep the same sheet. Fixed neighbours change offset by $D_i-1$ modulo two on a fixed arm. At the first fixed node all moving offsets occur together.

**Projection identity.** For $1\le d<h$,
$$
        m=(C_{d-1})_{vu},\qquad n=(C_{d+1})_{vu}.                \tag{2}
$$
The first formula extends to $h$, the second to zero. To verify it, reduce each $P_{ij,d}$ modulo $v^{2e}-1$, using $v$ here as the formal variable. Read its coefficient at the phase difference of the specified vertices. When one vertex is fixed every residue of the allowed parity has equal coefficient. This holds initially by $v^{D_i-1}[D_i]_v$ on the diagonal. At a moving node the recursion preserves sheets. A fixed neighbour contributes the same value to each moving sheet. At a fixed node the back step by $2(D_i-1)$ preserves parity, and a fixed neighbour is shifted by $D_i-1$ as required. The term for a moving neighbour has multiplier $1+v^2+\cdots+v^{2e-2}$ and sums the sheets exactly once. This proves the assertion by induction, including equality across allowed residues. The two lists now give the two consecutive coefficients of the allowed parity in the ordinary cover recurrence. Here $C_h=0$ and $C_{h-1}$ is conjugation. These are the terminal conditions of the finite ADE recurrence, also obtained by reducing the last two degrees of $P$.

**Algorithm.** For $0<d<h$ let $\epsilon_x$ be the distance parity of $x$ from $v$. Start with
$$
       b_x=\mathbf1_{x=v}+(C_{d+1-\epsilon_x})_{xu}.
$$
Equivalently the second term is just the **upper tail** for $x,u$ at gap $d-\epsilon_x$ with their own sheet difference. Sweep $p=0,\ldots,d$. At every $x$ with $\epsilon_x=p\bmod2$ do
$$
   s=b_x-\sum_{y\sim x}b_y,\qquad
   \text{emit }\max(s,0)\text{ copies of }x[p],\qquad b_x\gets\max(-s,0).
   \tag{3}
$$
There are no edges within a step. The list of emitted factors, with the offsets above, is the prediction. After precomputing the counts a sweep takes $O((d+1)|G_0|)$ integer operations for the tree with vertex set $G_0$. Use the unit at a surviving terminal contact and the original legs at zero gap.

For example take G with the three leaves first and the centre last. $AA$ at gap two starts at $(1,1,1,3)$. Reflecting the centre leaves $(1,1,1,0)$, and all three leaves emerge at slot one. At gap four start instead at $(1,1,1,2)$. The centre changes to one, the leaves change to zero and the centre emerges at slot two. These give $512$ and $29$ despite identical peak orders.

<a id="input"></a>
## 5. Why the algorithm works

### The combinatorial statement

Work on a bipartite ADE tree, in one parity component, in a window $0,\ldots,d$ with $d<h$. A letter $y[t]$ contributes the column
$$
        R(y[t])_x=(C_{t+1-\epsilon_x})_{xy}.                       \tag{4}
$$
Call a multiset compatible if any two letters at positive gap $g$ have $(C_{g-1})_{xy}=0$. The following statement applies to any finite multiset in the window, with multiplicities.

**Claim.** Starting (3) at the sum of (4) gives the unique compatible multiset of that class under the interior relations
$$
            y[t-1]+y[t+1]=\sum_{x\sim y}x[t].
$$

First, the recurrence kills the interior relations. Eliminating the last layer successively reduces everything to slots zero and one. Their columns are the coordinate vectors at the initial sinks, and a coordinate vector at each source plus its neighbouring sinks. This is a unitriangular basis. Thus (4) detects exactly the class.

**Uniqueness and extraction.** At step $p$ suppose the remaining letters start at $p$ or later, and use coordinates (4) rebased at that step. A letter at $p$ contributes $+1$ to its own surplus and zero to the others. A later $y[t]$ contributes $-(C_{t-p-1})_{xy}$ to the surplus at $x$, by the recurrence. In a compatible multiset a positive and a negative contribution at one vertex cannot coexist. Hence (3) extracts exactly the current letters and the updated coordinates are precisely (4) one step later for the remainder. This proves uniqueness if a representative exists.

**Existence by elementary linear algebra.** Orient the graph towards parity-zero sinks. Use vector spaces of dimensions given by the initial vector and arbitrary linear maps on the arrows. At each sink replace its space by the kernel of the incoming map from the sum of the neighbour spaces. Use the projections as the reversed arrows. At a generic choice of maps the incoming rank is maximal, and the new dimension and discarded cokernel dimension are exactly the two parts of (3). This stays true through any finite number of steps. Indeed full rank incoming matrices have arbitrary kernels of the requisite dimension, and a choice of basis in each kernel gives arbitrary full column rank outgoing matrices. The choices at distinct sinks are independent. This gives a dense open set at the next orientation up to change of bases, so one can impose the successive generic rank conditions together.

Here is a termination argument that avoids assuming a decomposition theorem. A single letter $y[t]$ can be built backwards from a one-dimensional space at $y$ at step $t$. Undo each earlier step at the new sources by taking cokernels of the maps into the sums of their neighbours. These maps are injective. To see this inductively, a kernel at a source splits off a simple summand since nothing maps into that source. The representation is indecomposable, starting with the simple. The only obstruction would therefore be the whole simple at a source being reflected. The backwards dimension rule would then give a negative coordinate, impossible by the nonnegativity of (4) at the preceding step. On the injective locus the cokernel operation is inverse to taking kernels of surjections, by the short exact sequence at each reflected vertex. Both operations preserve direct sums and recover the original maps there, which proves the assertion about indecomposability at each stage. The dimensions are (4) by the recurrence. These columns are nonnegative through this window by (2) on the covers, or the finite ADE recurrence.

Consequently a special representation with our given total dimensions, namely the direct sum constructed this way, is killed by the end of step $d$. The generic representation is killed too. In detail, at every step the iterated kernel spaces can be realized inside **fixed** sums of the original spaces as simultaneous kernels of polynomial matrices in the original arrows. To pass one more step impose the membership equations on each summand and the vanishing of the sum of the incoming maps. Reversed arrows are restrictions of coordinate projections. This induction makes the final dimensions upper semicontinuous, so zero at the special point implies zero generically.

Now undo the numerical sweep from zero, restoring emitted simples. If $x[p]$ was emitted, the post-step coordinate at $x$ was zero. In the expansion of later letters it is the sum of their nonnegative $(C_{t-p-1})_{xy}$. They must all vanish. The inverse recurrence plus the emitted simples restores the preceding vector. Descending induction produces a compatible representative with the original class, proving the claim.

### Counting the factors

Use the symmetric form $2I-G$. Every column (4) has squared length two, since rebasing to its own layer uses simple reflections. Different labels give different vectors by uniqueness for singletons. For letters at positive gap $g$, reflecting both up to the earlier layer computes their pairing as $(C_{g+1}-C_{g-1})_{xy}$. In particular distinct compatible output letters have nonnegative pairing. At equal layer different vertices are orthogonal.

For a contacting pair $X=v[0],Y=u[d]$, with $m>0$, the initial surplus at $v$ is $1-m$, and all other initial surpluses are nonpositive. No initial letter is emitted. Reversing the interval preserves the mesh and compatibility, hence uniqueness rules out the last layer too. For each emitted $W$,
$$
 2\ \le\ (X+Y,W)\ =\ (X,W)+(Y,W)\ \le\ 1+1 .
$$
The first bound uses the output expansion and the last uses distinct length-two roots and integrality. This proves multiplicity one and pairwise orthogonality. Taking half the squared norm of the total gives $k=2+n-m$. The pairing of two distinct roots is at most one, and is at least minus one since the positive columns cannot be opposites. This explains the bound $1\le k\le3$. A noncontacting input is already compatible.

### From these integers to a Laurent image

There are three specific representation-theoretic inputs.

1. In the contact direction the fundamental denominator order is $(C_{d-1})_{vu}$ on the indicated simply laced cover. The normalization is the one in [Fujita, Theorem 3.9](https://arxiv.org/pdf/1911.12693#page=15), “pole order of the normalized R-matrix”. We use the denominator matching and signed evaluation convention of [06](scalar.md) and [44](period.md) for W. Equation (2) checks the entire phase count algebraically.
2. For real first factor, the image of the renormalized checked braid “is equal to the head of” the ordered input, [Kang, Kashiwara, Kim and Oh, Theorem 3.12(ii)](https://arxiv.org/pdf/1404.4125#page=19). The same image is the simple socle in the target. Thus the predicted simple labels specify an actual intrinsic submodule of that ordered tensor product. Its injection and the quotient are fixed up to scalars. Multiplying by the first nonvanishing term of a scalar changes the order and overall coefficient but preserves that submodule.
3. Use the short-interval certificate of [38](short-interval.md). When the first algebraic input belongs to the prefix seed and the second is an internally commuting product, a compatible representative of their interior mesh class gives that head. A fundamental at the first slot qualifies. The certificate uses prefix Kirillov–Reshetikhin probes to identify the degrees and the compatible exchange matrix to eliminate their kernel. Its transfer uses the common interval seed and the simple basis, as detailed in [38, folding](head-audit.md) and [41](confluence.md). The relevant source statements include “both categories are Λ-monoidal categorifications of a common cluster algebra” in [Cao, Fujita and Murakami, Remark 6.38](https://arxiv.org/pdf/2609.08781#page=70), and the lattice condition “disjoint from all its shifts by non-trivial m-th roots of unity.” in [Neguț and Wang, Corollary 4.8](https://arxiv.org/pdf/2606.02471#page=37). A character identity by itself would lose ordering information.

This gives a conditional derivation independent of identifying any particular generic extension map. For a leading coefficient at $t_0$ write $S(t_0+\eta)=\eta^{-p}L+\cdots$. The construction predicts $\operatorname{im} L$ and its dimension. When $p>1$, further coefficients are needed to obtain the residue.

## 6. Scope beyond one pair

The combinatorial statement works for arbitrary multiplicities in the short window. For scattering, one safe extension is a prefix of mutually commuting fundamentals at the first slot against another internally commuting product later in the window. Assume the factorized scalar for those physical lifts. The head certificate applies, and additivity of the normalized order for these commuting blocks is the normality input of [37](geometry.md) and [41](blocks.md). Thus sum the orders across the two blocks and apply (3) once to the sum of **all** the columns. The two-letter formula for $k$ has no such extension. [The 512 test](block.md) gives a repeated output factor, and shows exactly how changing the physical lift can change the scalar.

For wider intervals, mixed orientations or simple bound states presented by noncommuting letters, the vanishing of a product of leading maps is a separate issue. A one-way count on constituent labels may overestimate the normalized order. In particular this rule does not solve the affine deficit of [40](euler.md) for arbitrary simple inputs. It has not been established here for the adjacent fold or the untwisted quantum loop cases of the transposed Toda theories. The next mathematical test is to find a replacement for (4) when the normality test in [41](blocks.md) fails, keeping the physical scalar separately. A proposed extension should first predict how much order is lost in one such example.
