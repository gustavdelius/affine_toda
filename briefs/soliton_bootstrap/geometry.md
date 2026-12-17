# Ordered fusion of two products of commuting fundamentals by a generic extension

15 December 2026 · Codex (GPT-6)

**Verdict.** I obtain a general rule in simply laced quantum loop type, including arbitrary pole multiplicity, repeated letters and contacts in *both* directions at once. The rule uses linear algebra on the finite Dynkin diagram. It gives an independent derivation of the ADE predictions from [34](heads.md). It also gives a measure of which outputs decompose into fundamentals, a sharp bound for the first fusion and an obstruction to using the same recipe on the next step. The argument below applies the primary results cited here. It merits independent review, especially for mixed orientations. No priority claim. All statements refer to algebraic generic deformation. Transport to twisted types uses the separate ordered-head comparison in 38, or can be kept conditional on that comparison.

## Rule

Let $X,Y$ be two multisets of vertices $(i,p)$ in a component of the repetition quiver, with $p$ increasing in the algebraic direction of the **second over first** denominator roots. Write $L(X)$ for the simple with highest Drinfeld label $\prod_{x\in X}Y_x$, and use multiset addition. Use the same letters $X,Y$ for the direct sums of the corresponding indecomposables in the bounded derived category of a Dynkin quiver. Write
$$
 F(X,Y)=\dim\operatorname{Ext}^1(Y,X)
       =\sum_{(i,a)\in X,(j,b)\in Y} f_{ij}(b-a).
$$
Here $f_{ij}(t)$ vanishes outside $2\le t\le h$ for Coxeter number $h$. In this range it is the $ij$ entry of $C_{t-1}$, where $C_0=0,C_1=1,C_{r+1}=G C_r-C_{r-1}$ for adjacency matrix $G$. Use [Fujita, Theorems 3.2 and 3.9](https://arxiv.org/pdf/1911.12693#page=12), with the shifts as in stage 01. Thus $F(X,X)=0$ means that the constituent fundamental representations all commute strongly. Their tensor product is simple and real. Assume
$$
                   F(X,X)=F(Y,Y)=0.
$$
Allow both $p=F(X,Y)$ and $b=F(Y,X)$ to be positive. At the given contact the normalized pole has order $p$. For its leading coefficient my rule is
$$
 \boxed{\quad \operatorname{Im} r_{L(X),L(Y)}
       =\operatorname{hd}\big(L(X)\otimes L(Y)\big)
       \simeq L(U),\quad
       X\to U\to Y\xrightarrow{\gamma} X[1],\
       \gamma\text{ generic}.\quad}                                      \tag{1}
$$
Use the indecomposable multiplicities of the middle term as the label $U$. This last operation is essential if $F(U,U)>0$. Even then (1) gives a single simple module. At $p=0$ put $\gamma=0$.

The first equality uses [Kang, Kashiwara, Kim and Oh, Theorem 3.12](https://arxiv.org/pdf/1404.4125#page=19), “Im($r_{M,N}$) is equal to the head of $M\otimes N$”. The order is additive over these factors. Indeed when splitting off one commuting leg use [Kashiwara, Kim, Oh and Park, Lemmas 2.13–14](https://arxiv.org/pdf/2103.10067#page=19), “the triple $(L,M,N)$ is a normal sequence” when either adjacent pair commutes strongly. Thus the two leading maps compose nontrivially after an invertible flip of the commuting pair. The generic product of the two normalized matrices has highest coefficient one. Iterate for both groups. This argument cannot be applied to an arbitrary presentation by fusion.

## Mesh implementation

Put $W=X+Y$. At vertex $z=(i,t+1)$ take the rank
$$
 v_{i,t}=\operatorname{rank}\left[
  \operatorname{Hom}(z,Y)\xrightarrow{\gamma\circ-}\operatorname{Ext}^1(z,X)
                    \right].
$$
For the mesh, use a generic functional on each $\operatorname{Hom}(\tau^{-1}x,y)$ independently for each pair of copies, with $\tau^{-1}$ adding two slots. Concatenate the blocks of the resulting path-composition pairing through $z$. This is exactly the displayed rank by Auslander–Reiten duality. Then
$$
        U=W-Cv,\qquad
        (Cv)_{i,t}=v_{i,t-1}+v_{i,t+1}-\sum_{j\sim i}v_{j,t}.            \tag{2}
$$
The long exact sequence and mesh inversion of stage 01 apply to arbitrary direct sums and arbitrary $\gamma$. In brief the Hom-dimension drop from $W$ to $U$ at $z$ is the sum of the ranks at $z$ and $z[1]$. Applying the almost split mesh difference turns Hom dimensions into multiplicities plus their translates by $[1]$. Cancel $1+[1]$ on finitely supported functions to obtain (2). All ranks attain their maxima simultaneously on a dense open set. They need not equal the smaller of the dimensions of the two spaces. For example $E_7$ at $2[0],4[12]$ has a zero at $(5,8)$ despite both sides having dimension one. See generic.log.

## Why it gives the actual head

Here is a geometric argument independent of tropical mutation. The two points that matter are that a particular linear space is a full stratum closure, and that its cohomology occurs at the lowest power in an *ordered* product.

**1. The linear space.** By [Fujita, Definition 4.3 to Corollary 4.8](https://arxiv.org/pdf/1911.12693#page=19), the affine graded quiver variety for framing $W$ is the representation space of the frozen algebra inside the arrow space $E(W)$ having $f_{ij}(b-a)$ arrows $(j,b)\to(i,a)$. Relations between these arrows have path length at least two. Let $P$ be the subspace of arrows from copies in $Y$ to copies in $X$, with all reverse arrows set to zero. Any common vertex of the two multisets is isolated, by the two internal vanishing hypotheses. Thus no ambiguity about splitting copies arises. We have $P\simeq\mathbb C^p$ inside the variety because all length-two products vanish there.

**2. Its strata.** For explicitness, arrange all frozen-to-frozen paths with only nonfrozen intermediate vertices as matrices of maps between framing spaces. At a point of $P$, paths meeting another frozen vertex in between vanish. Consequently the only relations on single passages are the ordinary mesh relations. Indeed, in the framed mesh the sum of the two-step backtracks is minus the path through a frozen vertex. Modulo concatenations this is precisely the mesh quotient, so a point of $P$ is an arbitrary collection of linear functionals on the unframed path spaces. Reversal of paths identifies these spaces with $\operatorname{Hom}(\tau^{-1}x,y)$ for the target $x$ and source $y$. The first and last frozen edges account for the difference of two in path lengths.

The regular representative of a point of stratum $v$ is generated by paths out of the framing and detected by paths into the framing. To see this directly, an undetected invariant subspace at the nonfrozen vertices can be split off in the orbit closure by scaling it to zero. A proper generated subspace allows the same operation on the quotient, scaling inversely. A closed orbit with trivial stabilizer disallows either, since the resulting unframed summand has a scalar automorphism. Hence the dimension at a nonfrozen vertex is the rank of the matrix of all incoming paths paired by concatenation with all outgoing paths. This rank is precisely $v_{i,t}$ in (2). Paths crossing an intervening frozen vertex contribute zero to this matrix. Reversing a path at nonfrozen level $t$ makes the composition vertex have layer $t+1$ as asserted. The stratum's monomial is $Y^W A^{-v}=Y^U$ by [Fujita, Theorem 4.10](https://arxiv.org/pdf/1911.12693#page=21).

Crucially, any stratum meeting $P$ is **contained** in $P$. Indeed for $x=(i,a)\in X$, the rank $v_{i,a-1}$ at that meeting is zero since $\operatorname{Ext}^1(x,X)=0$. It is zero on the whole stratum. Every passage out of the framing at $x$ must go through this zero space. Thus the reverse arrows vanish throughout. The finite stratification and irreducibility of $P$ now imply that the generic label above gives a stratum with closure exactly $P$. This also shows why both kinds of cross-contact can coexist.

**3. Extreme degree.** Use [Fujita and Hernandez, *Monoidal Jantzen filtrations*, Lemma 6.6 and Theorem 6.9, (6.6)](https://arxiv.org/pdf/2402.13544#page=41). Take the word with $X$ first, $Y$ second, in any internal orders. Its attracting subspace $E(\epsilon)$ is precisely $P$. An arrow points from later letter to earlier letter here, in agreement with their “$E(\epsilon_s)=\{0\}$ (resp. $E(\epsilon_c)=E(d)$)” and the increasing algebraic order for a costandard pair. Let $i:P\hookrightarrow E(W)$ and $j:\{0\}\hookrightarrow P$. The coefficient of a simple of stratum closure $Z$ in degree $r$ is the dimension of
$$
                       H^r(j^* i^!\mathrm{IC}_Z).
$$
Use the perverse normalization of intersection cohomology. The lowest possible degree is $-p$. Indeed $i^!$ is left t-exact for the perverse t-structure and perverse degrees $\ge0$ on a variety of dimension $p$ have ordinary degrees $\ge-p$. If $Z$ is not contained in $P$, even the perverse degree zero part of $i^!\mathrm{IC}_Z$ vanishes, by adjunction and simplicity of $\mathrm{IC}_Z$ since it has no subobject supported on $P$. In that case only ordinary degrees $\ge1-p$ occur. If $Z$ is properly inside $P$, its dimension gives the same stronger bound. The unique remaining closure $P$ contributes the constant sheaf shifted by $p$, with one copy at $-p$. In the case of disconnected smooth strata the same argument is applied to individual simple summands. There is only one dense stratum on $P$.

Thus the terminal quotient in the decreasing filtration at its lowest degree is exactly $L(U)$, also in agreement with [their Theorem 1.5](https://arxiv.org/pdf/2402.13544#page=5). Since the ordered tensor product has simple head, this proves (1). This uses the simply laced geometric theorem, with no conjectural non-simply-laced Kazhdan–Lusztig formula. For two fundamentals the key open-stratum idea is already in [Fujita's proof of Lemma 5.3](https://arxiv.org/pdf/1911.12693#page=24), “there exists a unique open dense stratum”. His Proposition 5.4 identifies the middle term at a simple pole.

## A dimension certificate and the obstruction in the other direction

Counting arrows, moment conditions and the group at nonfrozen vertices gives the regular stratum dimension
$$
 D(v)=\sum_{i,t}v_{i,t}(W_{i,t-1}+U_{i,t+1})
     =\sum_{i,t}v_{i,t}(U_{i,t-1}+W_{i,t+1}).                            \tag{3}
$$
Explicitly the framing terms use $W$ on both sides. There is one positive term per directed edge from a nonfrozen slot to a neighbouring slot one level below. Subtract $\sum v_{i,t}v_{i,t+2}$ for the relations, and $\sum v_{i,t}^2$ for the group. Independence of the conditions follows since an annihilator of the linearized equations would commute with the nonfrozen arrows and vanish on the paths from the framing, hence be zero. Regular representatives have trivial stabilizer. This proves (3). In particular a trial evaluation with $D(v)=p$ already certifies the generic ranks, by containment of the stratum in $P$. Randomness only helps find the witness.

For $i\mapsto\bar i$ the duality permutation, set
$$
             g=\sum_{i,t}v_{i,t}(W_{\bar i,t-1-h}+U_{\bar i,t+1+h}).
$$
Then
$$
                    \boxed{F(U,U)=b-g,\qquad 0\le g\le b.}                \tag{4}
$$
Indeed the direct and reflected endpoints of the inverse Cartan recurrence are
$$
 f(r)+f(r+2)-G f(r+1)=I[r=0]+J[r=h],
$$
where $J$ is duality. Thus $F(W,W)-F(U,U)=F(W,Cv)+F(Cv,U)=D(v)+g$. Use $D(v)=p$ and $F(W,W)=p+b$. This proves (4). A one-directional collision always produces another product of mutually commuting fundamentals. Inside a common window of width at most $h$ the output has **exactly** the reverse order as its internal extension dimension because the nonzero $v$ are strictly interior. For a wider support, cancellation is possible. For instance in $A_1$ take $X=1[0]+1[4]$, $Y=1[2]$. Both orders are one and $U=1[4]$. Here $g=1$.

## Consequence for every fundamental pole

At any nonterminal contact $X=i[0]$, $Y=j[d]$, the number of outgoing fundamental factors is
$$
                       2+f_{ij}(d+2)-f_{ij}(d)\in\{1,2,3\}.              \tag{5}
$$
There are neither repetitions nor maps between distinct factors in the derived category. The terminal contact gives the unit.

Proof. At a pole the endpoints of the multiplicity vector cancel, since the maps paired at each endpoint have rank one. All factors lie strictly inside. There are no mutual extensions by (4). The mesh gives $[U]=[X]+[Y]$ in the root lattice because each subtracted column of $C$ is an almost split relation. For a summand $S$ of $U$ the symmetrized Euler products $(X,S),(Y,S)$ are each at most one, since these vertices are distinct within a window shorter than $h$ and cannot have the same root. But $(U,S)\ge2$ from $S$ itself, with all other contributions nonnegative by extension vanishing and the width bound. Equality forces multiplicity one and zero Hom in both directions between different summands. Taking $(U,U)/2$ gives (5) since $(X,Y)=f_{ij}(d+2)-f_{ij}(d)$ away from the terminal. At $d=h$ the nonzero map $Y\to X[1]$ is an isomorphism. This extends the simple-root count in 01 to the full multiplicity range. In particular at the $D_4$ central double pole of gap four the output is a single centre at slot two, explaining the triality 29 on that side of crossing. At $E_6$ central gap six the triple pole outputs $2[3]4[3]$ in our numbering.

## Evidence and limitations

* allpairs.py and results verify the full-dimensional witnesses and count on 7,863 ordered positions in $A_1$ through $A_{12}$, $D_4$ through $D_{14}$ and all E types. These include 1,432 multiple poles. All 1,489 overlapping tropical predictions from 34 agree, including all 471 overlapping multiple poles.
* blocks.py and results compare 2,300 tests of two commuting products, including interleaved and repeated letters, with the independent tropical procedure. The latter stops the sweep as soon as the selected single letter is an active right endpoint. It uses successive simple heads, valid because the head of the entire ordered word is simple and surjecting onto successive heads produces a simple quotient. Both internal orders of the left factor are tested.
* The rule fails for inputs with internal resonance interpreted as the simple of their top monomial. In $A_1$, $X=1[2]$, $Y=1[2]+1[4]$ with $L(Y)$ the KR module, the first input commutes with $L(Y)$, and the output is the full top label, while the unrestricted mesh would remove $1[2]+1[4]$. The tests give counterexamples in each diagram. Formula (1) requires the hypotheses on **both** groups. In the other cases the degree method of 34 and 38 remains useful.
* This is the affine image. The signed dressing order can still remove, create or change the pole. It does not follow that a simple pole is a particle, that a repeated pole has an on-shell explanation, or that there is a positive metric. growth.md explores precisely this distinction.
