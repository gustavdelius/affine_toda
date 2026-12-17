# A stability condition with a floating Coxeter angle

> Use the [revised chamber ranges](walls.md). The sign test in §7 is withdrawn. See [the controls and the missing no-zero hypothesis](selection.md).

15 December 2026 · Codex (GPT-6)

**Result.** On finite ranges of the internal grading of the Toda order one can construct the slicing, prove compatibility under enlarging the range, and determine every stable object. The first chamber works in all four reduced non-simply-laced families. In $G_2$ I can locate the first wall exactly and construct the next chamber. In $F_4$ I can do this for even support diameter. The $G_2$ crossing adds four rows of extensions. Two involve a relative Coxeter translation, and one crosses the cohomological shift.

**Physical test.** The phase difference at the first crossing in both exceptional theories is $(j+m s_2-w)/2$ for levels $j,m$ on the first two quantum nodes. This is exactly where a simple pole enters the physical strip in the proposed neutral bootstrap. Its direct-channel residue has the wrong sign for a positive-norm bound state. See §7 for the derivation and the assumptions.

The useful algebraic fact is independent of all angles. **Every finitely generated graded module has a finite filtration obtained from inverse relative Nakayama translation.** The factors come from single-variable modules at the vertices. It is the order of this filtration that can fail as the coupling moves. This separates a question about the order from a question about stability.

The mathematical statements are about representations. No residue, choice of scalar, or conjectural interpretation of a stable object as a particle enters the proof. The four rows give neutral classes. Their particle interpretation is open.

## 1. The category and the claim

Number the quantum diagram from its short end. Put $e=2$ except in $G_2$, where $e=3$. Use $d_i=1$ on short vertices and $d_i=e$ on long ones, $r_i=e/d_i$, $s_i=r_i/e$. Our parameters are

| Quantum diagram | Number of short vertices | $r$ | $b$ |
|---|---:|---:|---:|
| $B_n$ | 1 | $n$ | $n-1$ |
| $C_n$ | $n-1$ | $n$ | 1 |
| $F_4$ | 2 | 6 | 3 |
| $G_2$ | 1 | 3 | 3 |

Over a field $\mathbb{k}$ write $S=\mathbb{k}[z^e]$, $R_i=\mathbb{k}[z^{r_i}]$, with $\deg z=1$. Let $\mathcal O$ be the upper triangular matrix order with entry $R_j$ at $(i,j)$ for $i\le j$, with the ordinary product. A left module has arrows from $j$ to $j-1$ linear over $R_{j-1}$. Use finitely generated graded modules and degree-zero maps. Let $P_i=\mathcal O e_i$, $X$ raise generator degrees by one, $\nu$ be relative Nakayama over $S$, and $\tau=\nu[-1]$. Set
$$
 N_i(m)=P_i/z^{m r_i}P_i,\qquad m\ge1,
$$
using right multiplication in the corner. Call $X^a\tau^{-k}N_i(m)$ an elementary neutral object. The analogous translates of $P_i$ are the rays.

For integers $u\le v$ let $\mathcal D_{[u,v]}$ be the **full** triangulated subcategory of perfect graded complexes whose cohomology has internal degrees in $[u,v]$. Its diameter is $p=v-u$. This is an intrinsic condition on support. All the Homs are computed in the original category. The standard truncations stay inside it. In fact the vertex and arrow presentation by induced modules, followed by the length-one free resolutions at vertices, gives global dimension at most two.

Take $w>2$ irrational, $T=rw+b/e$, $h_1=0$ and $h_{i+1}=h_i-(w+1-s_i)/2$. Use
$$
 Z(P_i)=\mu_i e^{\mathrm{i}\pi h_i/T},\qquad
 Z(XM)=e^{i\pi/(eT)}Z(M),\qquad Z(\tau M)=e^{i\pi w/T}Z(M).
$$
Here $\mu_1=1$ fixes the scale. The positive $\mu_i$ are specified below. An angle $\phi$ is in units of $\pi/T$ and is **lifted**. A shift $[1]$ subtracts $T$. Maps of semistable objects go from higher to lower angle and Harder–Narasimhan (HN) factors occur from low to high, starting with the subobject. In [Bridgeland's Definition 3.3](https://arxiv.org/pdf/math/0212237#page=10), “$\mathcal P(\phi+1)=\mathcal P(\phi)[1]$”. Use $\overline Z$ and $-\phi/T$ to recover that convention.

**First chamber.** If
$$
 \boxed{p<e(w-1)}
$$
there is a locally finite Bridgeland stability condition on $\mathcal D_{[u,v]}$. The stable objects, up to shift, are precisely the elementary neutrals supported there, with $0\le k<r$. Their angles are
$$
 \phi(X^a\tau^{-k}N_i(m))=h_i-kw+a/e+(m s_i-T)/2.                 \tag{1}
$$
Every slice is semisimple. The condition is unique if these objects are required even just to be semistable at these lifts. Nested ranges satisfying the bound give the same HN filtration on their overlap. In $G_2$ the larger bound $p<T-2=3w-1$ holds and is sharp for this list of stable objects.

At fixed $p$ the condition thus exists for all sufficiently large $w$. At fixed $w$ the bound is finite. It does not exhaust the category at that coupling. The construction has translation covariance between ranges, and the prescribed phase change under $\tau$ whenever an elementary object and its translate are compared. A single range need not be preserved by $\tau$.

### Inputs and normalisation

I use the [graded period and concentration calculation](period.md) in the following precise form. Write $D_i=1+x+\cdots+x^{d_i-1}$, $C_{ij}=\mathbf1_{i\le j}D_j$, $A=-C^{-1}C^*$, where star transposes and inverts $x$. For $0\le k<r$,
$$
 X^b\tau^r\simeq[-1],\qquad F_{ki}=\tau^{-k}P_i
 \text{ is a graded }S\text{-free module},\qquad
 \operatorname{Hilb}((F_{ki})_j)=\frac{(CA^{-k})_{ji}}{1-x^e}.
$$
The first formula is independent of $k$. The argument needs the concentration result as well as the Euler matrix. Right multiplication by $z^{r_i}$ on $F_{ki}$ is injective since its $d_i$th power is multiplication by the central parameter. The quotient by its $m$th power is therefore $\tau^{-k}N_i(m)$, an ordinary module. In particular
$$
 V_k=CA^{-k}\operatorname{diag}(D_i^{-1})
$$
has as columns the actual vertex Hilbert polynomials of the level-one factors. Level $m$ multiplies column $i$ by $1+x^{r_i}+\cdots+x^{(m-1)r_i}$.

For clarity, $Z$ is well-defined on classes. Put $x=e^{i\pi/(eT)}$, $u_*=e^{i\pi w/T}$. The left eigenvector equation for $A$ on projective classes reduces to
$$
 2\cos\!\left(\frac{\pi(w+1-s_i)}{2T}\right)\mu_i
 =\mu_{i+1}+\frac{\sin((d_i/d_{i-1})\pi/(2eT))}{\sin(\pi/(2eT))}\mu_{i-1},
$$
omitting absent neighbours. This follows by taking successive differences of columns, or from the [mesh equation](mesh.md). The final boundary holds by the determinant in the graded calculation. In $B,C$ its normalised factor is $1+u_*^r x^b$, and in $F,G$ it is $1-y+y^2$ with $y=u_*^{r/3}x^{b/3}=\exp(i\pi/3)$. At $w=\infty$ the positive solution is the Perron vector of the path with the respective edge multiplicities. Equivalently its largest eigenvalue is $2\cos(\pi/(2r))$, by the same polynomials at $x=1$ and the smallest positive root angle. Along the continuous branch no component can be the first to vanish since the off-diagonal coefficients are positive and the path connected. Finally $Z(N_i(m))=(1-x^{mr_i})Z(P_i)$ gives (1) for $0<m s_i<T$. A supported elementary object has $(m-1)r_i\le p$, so all lengths used in the first chamber and in the next $G_2$ chamber meet this test.

## 2. A filtration with no choice of phases

This part also works for finitely generated modules whose grading extends indefinitely to the right. Use graded internal Hom, with all homogeneous degrees retained. Let $I=\nu\mathcal O$ as a bimodule, $I_i=\nu P_i$. The inverse equivalence is $\tau^{-1}=\operatorname{RHom}_{\mathcal O}(I,-)[1]$. The $I_i$ are vertexwise free so have projective dimension at most one. Starting at $Q_0=M$ define
$$
 Y_a=\operatorname{Hom}^{\mathrm{gr}}_{\mathcal O}(I,Q_a),\qquad
 Q_{a+1}=\operatorname{Ext}^{1,\mathrm{gr}}_{\mathcal O}(I,Q_a).
$$
There is a truncation triangle
$$
 Y_a[1]\longrightarrow\tau^{-1}Q_a\longrightarrow Q_{a+1}\longrightarrow Y_a[2].
$$
Since $\tau^{-1}$ is right t-exact, $Q_a=H^0(\tau^{-a}M)$. Hence $Q_r=0$ by the period.

**Why the factors are so simple.** Every horizontal arrow of $Y_a$ is injective. It is precomposition with $I_{i-1}\to I_i$, the surjection dual to the inclusion of right projectives by the arrow. The inclusion is split over $S$ by projection onto the common entries. A module $Y$ with injective arrows is filtered, starting at $i=n$ and descending, by
$$
 P_i\otimes_{R_i}(Y_i/Y_{i+1}),\qquad Y_{n+1}=0,
$$
where the quotient uses restriction of scalars. Indeed remove the subrepresentation generated by the last vertex and repeat. Each quotient at a vertex splits into shifted free modules and finite strings over the one-variable graded ring. These give $P_i$ and $N_i(m)$ and their internal translates. In the finite support case all are strings.

Apply $\tau^{a+1}$ to the truncation triangle. On $Y_a[1]$ its factors have become the above factors acted on by
$$
                 \tau^{a+1}[1]\simeq X^{-b}\tau^{-(r-1-a)} .
$$
They are ordinary modules by concentration. Starting at $Q_r=0$ and working backwards now shows that each transformed triangle is a short exact sequence of modules. Thus $M$ has a filtration with blocks in the order
$$
 k=r-1,\ldots,0,\qquad i=n,\ldots,1\text{ within each } k.          \tag{2}
$$
Within one block the factors occur as a direct sum. The filtration by blocks is functorial before decomposing the vertex modules. Every factor is a subquotient of $M$. In particular the process never enlarges its internal support.

This argument explains why a list of translates that looks too small can suffice even in a representation-infinite category. The list describes factors. It need not parametrise the indecomposables.

## 3. Ordering the factors

**First, a test without any support bound.** Any two rays or elementary neutrals of lengths $L=m s_i<T$ obey the required Hom ordering, with every internal, Coxeter and cohomological translate allowed. A nonzero map at equal angle forces isomorphism.

Apply common equivalences to put the source at $P_i$ or $N_i(m)$ and the target at $X^a\tau^{-k}P_j[d]$ or $X^a\tau^{-k}N_j(l)[d]$, $0\le k<r$. Write $L'=l s_j$ for a finite target. The unshifted vertex spaces before $X^a$ start in degree at least zero. A nonzero map requires $k\ge i-j$. Both facts follow from $M_k=CA^{-k}$ since $(C^*)^{-1}C$ is polynomial with only one subdiagonal, using $D_i\mid D_j$ for $i\le j$. Thus
$$
 g=kw+h_i-h_j\ge0,
$$
strictly unless $k=0$, $i=j$. For a projective source $d=0$, $a\le0$ and the angle difference is $g-a/e$, with an additional $(T-L')/2$ for a finite target. For a finite source only $d=0,1$ can occur. If $d=1$, $a\le mr_i$ by the relation projective. The difference is at least $g+(T-L)/2$ for a ray target, or $g+T-(L+L')/2$ for a finite target.

For $d=0$ a finite source cannot map to a ray. With finite target we need $a\le0$ and $-a+mr_i\ge lr_j$. Indeed lift the image of the generator to the free lattice at vertex $i$. Multiplying it on the left by $z^{mr_i}$ gives a nonzero vector in the relation submodule of the target, whose degrees start at $lr_j$ before shifting. Hence the gap is at least $g+|L-L'|/2$. Equality at angle zero difference requires equal indices, lengths and shifts, and endomorphisms are scalars. This proves the test.

**An estimate for extensions.** In column $i$ of $V_k$ write $\alpha_{ki},\beta_{ki}$ for the least and greatest exponents anywhere in the column. There is a nondecreasing sequence $c_k$ in $[0,b]$ with $\alpha_{ki}\le c_k\le\beta_{ki}$ for every $i$.

| Type | $c_k$, starting at $k=0$ |
|---|---|
| $B_n$ | $\max(0,k-1)$ |
| $C_n$ | 0 |
| $F_4$ | $0,0,0,1,1,2$ |
| $G_2$ | $0,0,1$ |

Here is a verification. For a row vector $v$ of $V_k$ the next row $v'$ at the same vertex satisfies
$$
 v'_j-v'_{j-1}=x^{d_j-1}\big((D_{j+1}/D_j)v_{j+1}-v_j\big)
$$
with the exterior terms zero. In $B_n$ this gives $v'_j=xv_{j+1}+v_2-v_1$. Starting at row $k+1$ of $V_0$, the first $k-1$ steps simply shift the initial string and multiply by $x$ at each step. Step $k>0$ adds $x^{k-1}$ everywhere. In $C_n$ the first $n-2$ outputs are $v_{j+1}-v_1$, the last two are $(1+x)v_n-v_1$ and $v_n-v_1$. At row $k+1$ the constant coefficient after $k$ steps is one throughout. For the exceptional cases the same recurrence gives the pairs $(\max_i\alpha_{ki},\min_i\beta_{ki})$ in order
$$
 F:\ (0,0),(0,0),(0,1),(1,1),(1,1),(2,2),\qquad
 G:\ (0,0),(0,1),(1,1).
$$

Consider any complex in the range. Use its Postnikov filtration from lowest cohomological degree upwards and refine by (2). For an earlier factor $F$ and a later factor $G$, remove their common shift and write
$$
 F=X^a\tau^{-k}N_i(m)[q],\qquad G=X^c\tau^{-l}N_j(n),\qquad q\ge0.
$$
We need only control a possible nonsplit gluing $\operatorname{Hom}(G,F[1])\ne0$. For $q=0$ we have $k\ge l$, and if $k=l$ then $i\ge j$. Direct summands within a block can be preordered by phase. For $q>0$ a nonzero gluing requires $q=1$ and $k<l$, by applying $\tau^l$ and using projective dimension one of $N_j(n)$, concentration and the period. In either situation put
$$
 d=k-l+qr,\quad 0\le d<r,\qquad R=c+n r_j-a+qb .
$$
After the rotation the target of the connecting map is $X^{a-qb}\tau^{-d}N_i(m)[1]$. Its vertex $j$ must meet the relation generator, hence $d\ge j-i$ and $R\ge0$.

The support endpoints of $F,G$ satisfy $a+(m-1)r_i+\beta_{ki}\le v$ and $c+\alpha_{lj}\ge u$. Substitution gives
$$
\begin{aligned}
 2e(\phi_G-\phi_F)
 &=2e(dw+h_j-h_i)+R+qb-(a+mr_i-c)\\
 &\ge 2e(dw+h_j-h_i)-r_i-p+R+qb+\beta_{ki}-\alpha_{lj}.          \tag{3}
\end{aligned}
$$
The last three terms are nonnegative in sum by the table, including the case $k<l$. Outside a single split block,
$$
            2e(dw+h_j-h_i)-r_i\ \ge\ e(w-1).
$$
For $d=0$ this uses $i>j$. For $d\ge1$ and $j>i$ the first step subtracts $e(w+1)-r_i$, cancelling the final $-r_i$, and every further matched step costs less than $2ew$. For $j\le i$ the bound is immediate. This proves strict ordering wherever the extension can be nonsplit.

**Conclusion.** Refine each split block in phase order. Adjacent inversions now have zero connecting Hom and can be swapped by splitting their two-factor subquotient and using the octahedral axiom. Only pairs inverted in the original list are swapped. Equal phases from different blocks also split, by the same strict estimate. Grouping ties gives HN triangles. Taking direct sums of the proposed stables at each angle satisfies all slicing axioms by the first test. There are finitely many stables up to shift in the range, so the slicing is locally finite and the support property on its finite-rank Grothendieck group follows by taking the minimum of $|Z(E)|/\|[E]\|$ on this finite list. The slices are semisimple by the equal-angle Hom test.

Any other slicing keeping these factors semistable has exactly the same HN filtrations, hence the same semistables at every phase. This proves uniqueness and the overlap statement. It also proves that any eventual global slicing keeping the elementary factors semistable must reproduce these filtrations on the indicated ranges. No general restriction theorem for stability conditions is required.

## 4. The first wall for triality

For $G_2$ write $T=3w+1$. Translate the range to $[0,p]$. Measure angles relative to $N_2(1)$ in units $\delta=\pi/(6T)$, so a grading shift adds 2 and $[1]$ subtracts $6T$. Write $[a,b']$ for the extreme occupied grades of an object. These are **actual endpoints**, in contrast to the shift powers in (3).

| Type | Representative before shifting | Support before shifting | Angle in units of $\delta$ |
|---|---|---|---|
| $C$ | $N_1(m)$ | $[0,3m-3]$ | $a+b'+1+T$ |
| $B$ | $N_2(m)$ | $[0,m-1]$ | $a+b'$ |
| $U$ | $\tau^{-1}N_1(m)$ | $[0,3m-1]$ | $a+b'+1-T$ |
| $V$ | $\tau^{-1}N_2(m)$ | $[0,m]$ | $a+b'+1-2T$ |
| $W$ | $\tau^{-2}N_1(m)$ | $[1,3m]$ | $a+b'+1-3T$ |
| $L$ | $\tau^{-2}N_2(m)$ | $[1,m]$ | $a+b'+2-4T$ |

The order (2) is from the bottom row upwards. In these units the shift $[1]$ reduces the angle by $6T$. In (3) the only cases needing a sharper estimate are $d=0,i=2,j=1$ and $d=1,i=1,j=2$. In the former the bound before adding $R$ and the two endpoint slacks is $3w-1-p$ plus $0,1,0$ for $k=0,1,2$. In the latter it is $3w-1-p$ plus $0,1,0$ for $(k,l)=(1,0),(2,1),(0,2)$. This proves the enlarged first chamber. For all other different blocks $2e(dw+h_j-h_i)-r_i\ge6w-3$, already sufficient below.

**Second chamber.** Suppose
$$
                     T-2<p<T-1,\qquad w>2.
$$
The stable objects comprise the old list plus the middle terms of the nonsplit triangles $F\to E\to G\to F[1]$ below, with all common shifts understood. The displayed pairs specify their type and support. In the last row $C[1]$ means the shift of a module.

| Quotient $G$ | Subobject $F$ | Allowed $c$ |
|---|---|---|
| $C[0,c]$ | $B[c+3,p]$ | $c=3j-3$ |
| $B[0,c]$ | $U[c+1,p]$ | $c=p-3j$ |
| $W[0,c]$ | $L[c+1,p]$ | $c=3j-1$ |
| $L[0,c]$ | $C[c+3,p]$ shifted by $[1]$ | $c=p-3j$ |

In every row $1\le j\le\lfloor p/3\rfloor$. In the last triangle both cohomology modules survive, by the long exact sequence of cohomology. These four rows give $4\lfloor p/3\rfloor$ extra stable isomorphism classes up to cohomological shift, in this range. The first and third rows are related by $X^{-1}\tau^{-2}$, as are the second and fourth. This gives two families modulo the translations. To see why they stay distinct, move to $w$ large enough for the first chamber. Then the two constituents in each triangle are ordered HN factors. Their order by node differs between rows one and two. Applying a common translation preserves that order and the two node labels. Even if the translated support leaves the range, uniqueness of the two ordered filtrations follows by the same Hom vanishing of §3 in the ambient category. The node labels of an elementary factor are intrinsic since the equal-phase Hom test there requires the same node after reducing the relative power of $\tau$. The result refers to the constructed slicing, with the same HN compatibility for nested ranges through these two chambers.

**Proof.** Put $T_0=p+2$ and $\epsilon=T_0-T\in(0,1)$. Use $T_0$ only as a real number to sort the linear formulas in the table. There is no quantum-group computation at a root of unity. At $T_0$, (3) is nonnegative for every potentially nonsplit pair in the original filtration. A tie between different blocks requires $R=0$, both endpoint slacks zero, and one of the four zero corrections above. Thus the quotient begins at grade zero, the subobject ends at $p$, and the relation degree gives precisely their displayed starts. For example in row one the relation is at $3j$, and in row four rotating by $\tau^2$ replaces the shift $[1]$ by $X^{-3}\tau^{-1}$. For each pair the connecting space is one-dimensional. After the rotation the generator is strictly before the target, while the relation meets its degree-zero space at vertex $j_{\mathrm{source}}$. This space has dimension one by $V_0$ or $V_1$. This also verifies that all these extensions exist.

Sort the original list at $T_0$ by splitting inversions, keeping the original order at ties. Within one tied group there is at most one pair of types and endpoints from the four rows. Indeed each elementary angle has form $sT+a+b'+t$ with $0\le t\le2$, and the coefficient $s$ specifies the type and shift uniquely. If two coefficients differ by at least two, the difference at $T_0$ in the direction of the greater coefficient is at least $2T_0-2p-2=2$. For adjacent coefficients the row and $c$ are fixed by the common angle. Repeated copies are allowed. All other factors of the tied group split off since their relevant forward extension groups vanish. Thus the group is a sum of copies of $F,G$, other elementary factors, and copies of $E$ obtained by reducing a matrix of extension classes to rank normal form. This argument only uses the direction of gluing in (2) and the Postnikov filtration.

**Crossing.** Distinct wall angles stay strictly ordered. For coefficient difference one the nonzero wall gap is an integer at least one. For difference $D\ge2$ the lower bound $DT-2p-2$ is positive since $T>p+1$. Within each tied pair at the new coupling we have
$$
                 \phi_F-\phi_G=\epsilon
$$
in the rescaled units, and $Z(E)=Z(F)+Z(G)$ has angle strictly between them. Sort the direct sums in the tied groups at this new angle. This provides the required HN triangles.

It remains essential to prove Hom ordering for the proposed extra stables. For distinct elementary objects in this range any nonzero map has gap **at least one** in the rescaled units. In §3 for degree zero a positive $g$ suffices. When $g=0$ the same-node interval estimate gives at least $1/6$ in the old units for distinct lengths, and a distinct shift gives at least $1/3$ for equal lengths. For degree one use $L,L'\le p/3+1$ and $T>p+1$. A map between an elementary object and $E$ requires a nonzero map with at least one constituent. The interval between the constituents has width less than one, so only the identities of constituents could spoil ordering. But
$$
 \operatorname{Hom}(G,E)=\operatorname{Hom}(E,F)=0,\qquad
 \operatorname{End}(E)=\mathbb{k} .
$$
Indeed the two endpoints are Hom-orthogonal, and the connecting morphism is nonzero. Applying Hom to the triangle proves all three assertions. For two distinct extensions the same constituent test applies twice. Their endpoints are disjoint as isomorphism classes. If the extensions come from different wall angles, all endpoints retain that order. At the same wall angle there is only one nonsplit isomorphism class. This proves the slicing and local finiteness as before. Every new $E$ meets both extremes of the range. Restrictions to a smaller first-chamber range retain the elementary filtrations already proved there.

**Why extra factors are unavoidable even beyond this range.** Consider the first row with $j=1$. In the representation $(M_2,M_1,f)$ the nonzero extension simply joins the initial bottom slot in degree zero to the bottom slot in degree three by multiplication by $z^3$. The upper string starts in degree three. If a global slicing keeps every elementary ray and neutral of short length semistable, this $E$ cannot have an HN filtration made only from those objects. Any incoming map from an elementary object into $E$ has source angle at least $\phi_F$, and any outgoing map to an elementary object has target angle at most $\phi_G$. Indeed apply the preceding gap argument against the two endpoints, now allowing the other object arbitrary support. The degree-one bound still works because one of the lengths is at most $p/3+1$ and the other is less than $T$. For a ray use the corresponding estimate of §3. Since $\phi_F>\phi_G$, this contradicts the order of the first and last HN factors, which have nonzero maps into and out of $E$. Thus there must be an additional kind of semistable factor if a global slicing exists. This last argument alone does not force $E$ itself to remain stable in the larger category.

For example $w=\sqrt{17}$ gives $T\simeq13.3693$. All diameters through 11 have the first list. At diameter 12 the four rows add 16 stable classes. In the first row $j=1$ joins $N_1(1)$ to $X^3N_2(10)$. Their separation is $(14-T)\pi/(6T)$.

## 5. The first crossing in $F_4$ depends on parity

Put $t=2w$ in this section, so $T=3t+3/2$. For $p<t-2$ we already have the first chamber. For
$$
                         p+1<t<p+2
$$
the answer depends on the parity of $p$. **Odd $p$ retains the elementary list. Even $p$ adds exactly $p$ stable objects up to shift.** At fixed even diameter this gives the first wall as $w$ decreases from infinity. For odd diameter the result is a longer interval of validity, without classifying the next wall.

For even $p$ write $j=1,\ldots,p/2$, $m=p/2+1-j$. Each row is one nonsplit extension $F\to E\to G\to F[1]$.

| $G$ | $F$ |
|---|---|
| $N_1(j)$ | $X^{2j} N_2(m)$ |
| $N_2(j)$ | $X^{2j}\tau^{-1}N_1(m)$ |

Both vertices are short on the quantum side. In the second row $\tau^{-1}N_1(m)$ is a string only at vertex 2. This first crossing takes place entirely on the equal-length part of the diagram. The double edge enters the control of all the other extensions. By contrast, in triality the very first crossing already requires the unequal spacings.

**Verification.** Use (3) and write the gap in units $\pi/(4T)$. The leading candidates have $(d,i)=(0,j_{\mathrm{source}}+1)$ or $(1,j_{\mathrm{source}}-1)$ where $j_{\mathrm{source}}$ is the node of $G$. Other different blocks have lower bound at least $2t-4-p>0$. For the leading candidates, subtract $t-2-p$ from the right side of (3), setting $R=0$. For $d=0$ the added cost is
$$
  \beta_{li}-\alpha_{l,j_{\mathrm{source}}}+(0,1,2)_{j_{\mathrm{source}}}
  \quad(j_{\mathrm{source}}=1,2,3).
$$
For $d=1$ it is $\beta_{ki}-\alpha_{l,j_{\mathrm{source}}}+3\mathbf1_{l=5}$ with $k=l+1\bmod 6$. The extrema are
$$
\begin{array}{c|c|c}
 k & (\alpha_{ki})_{i=1}^4 & (\beta_{ki})_{i=1}^4\\\hline
 0&0000&0000\\
 1&0000&0110\\
 2&0000&1211\\
 3&1111&2221\\
 4&1111&2321\\
 5&2222&3322
\end{array}
$$
Only the two rows displayed above have zero cost. Both require $R=0$ and both endpoint slacks zero. They concatenate two strings with step 2, proving the parity assertion. The relation meets a one-dimensional space by $V_0$ and $V_1$ and the generator misses, as in triality.

For completeness, to check the sorting argument of §4 subtract the common angle $-2T$ in the rescaled units. On $X^a\tau^{-k}N_i(m)[q]$ the remaining angle is
$$
   a_{\min}+a_{\max}-s t+\kappa,\qquad
   s=2k+i-1+12q,\qquad
   \kappa=r_i-\mathbf1_{i=4}-\alpha_{ki}-\beta_{ki}-6q .
$$
Here $a_{\min},a_{\max}$ are the extreme occupied degrees. For $s=0,\ldots,11$ the pairs of possible constants are
$$
 (2,3),(2,2),(1,2),(0,1),(0,1),(0,0),(-1,0),(-1,-1),
 (-2,-1),(-2,-2),(-3,-2),(-3,-2).
$$
Adding 12 to $s$ subtracts 6 from both entries. For coefficient differences at least two the smaller coefficient has no smaller constant, so the wall order persists since $2t>2p$. For difference one use integrality at $t_0=p+2$ and $0<t_0-t<1$. At a given tied angle there is at most one relevant pair. In the two rows the quotient angles at the wall after the common subtraction are $2j$ and $2j-t_0$, disjoint even under common cohomological shifts. The Hom gap is at least one unit by §3, now using $L,L'\le p/2+1$. The matrix reduction, Hom tests and uniqueness of HN filtrations for a specified list in §4 apply verbatim. In particular a list containing only elementary stable factors already fails here by the same incoming and outgoing map argument.

For $w=\sqrt{17}$ this describes diameters through 7. Diameter 7 is odd and has no extra stable objects. For $w=\sqrt{14}$ it describes diameters through 6, with six extra stable objects at diameter 6.

## 6. A highest root that breaks up in the larger category

Here is a concrete reason to insist on compatibility with the surrounding representations. Return to $G_2$. In grades $0,1,2$ the upper vertex is a chain $0\to1\to2$ and each of its three sites has a separate arrow to a lower leaf. This is an $E_6$ quiver. The lower step is three, so no lower arrow or commutation relation fits in this range. The derived description is literal. Projective resolutions at internal degrees outside the range on the right cannot map back into it, since degrees never decrease. Truncating those resolutions at the right end computes the same Ext groups. The table in §4 gives 20 stables up to shift, with counts
$$
                         (C,B,U,V,W,L)=(3,6,1,3,1,6).
$$

Require the two upper arrows to be isomorphisms. This gives the $D_4$ star with one source and three sinks. It is extension closed and full. Its derived embedding is fully faithful since both quivers are hereditary and degree-one extensions agree. This is the star of the cubic exchange at level three. Its thin projective is $B=N_2(3)$ and the three leaves $C_0,C_1,C_2$ are the three neighbouring terms of the [exchange triangle](exchange.md). The quotient by the leaves is the simple at the centre of the star.

Let $H$ have a plane at the centre, a line at each leaf, and three linear forms with pairwise different kernels. This is the highest root $(2;1,1,1)$. In the ordinary star heart with the Toda charges **it is stable**. To see this let $\delta=\pi/(6T)$, $\gamma=(T+1)\delta$ and rotate so that the sum of the leaves is positive real. Write $M=|Z(B)|$. Then
$$
 Z(B)=Me^{-i\gamma},\quad Z(\text{central simple})=-Me^{i\gamma},
 \quad Z(H)=-2iM\sin\gamma .
$$
The leaves have equal modulus with angles $-2\delta,0,2\delta$. These simples lie in a common open half-plane since $2\delta<\gamma$. A leaf-only subobject has higher angle than $H$. A central line reaches at least two leaves. Its subobject has charge $Z(B)$ or $Z(B)-Z(C_j)$, with positive real part since
$$
 \operatorname{Re}Z(C_j)\le\frac{2M\cos\gamma}{1+2\cos(2\delta)}<M\cos\gamma .
$$
There are no other proper nonzero subobjects. This proves stability in the star.

**In the six-vertex category its HN factors are**
$$
 \boxed{\quad X^2 L_0,\qquad \tau^{-1}N_2(2),\qquad N_2(1)\quad}         \tag{4}
$$
where $L_0$ is the simple supported at grade zero on the upper row. In the units of §4 the three angles are $2(3-2T),3-2T,0$. Neither a new charge nor a different coupling was needed to change the verdict. The missing subobject was a line at the **last** upper site and the missing quotient was the first breather at the **first** site. Neither belongs to the star.

### The filtration for arbitrary length

Use $R=\mathbb{k}[z]$ and $S=\mathbb{k}[z^3]$. For $m\ge3$ replace the central plane by a constant plane along grades $0,\ldots,m-1$ with identity upper arrows. Put a line at each lower grade, joined by identities in steps of three. Take the same three forms $f_0,f_1,f_2$ periodically. Call the module $H_m$. The quotient onto $N_2(1)$ is $f_0$ at the first upper grade and the identity at the first lower one. Its kernel contains $X^{m-1}L_0$ at the last upper grade, namely $\ker f_{m-1}$. The intermediate subquotient has the following data.

* At the top, $\ker f_0$ includes into a constant plane, which finally projects to the quotient by $\ker f_{m-1}$.
* At the bottom there are the lines from degree 1 through $m-1$ with step three. The arrow at each such grade is the corresponding form.

**Identification on maps.** Choose coordinates $u_0+u_1+u_2=0$ for the plane with $f_a(u)=u_{a-1\bmod 3}$. There is no modulus in three distinct projective lines. The model of $\tau^{-1}P_2=X^3\nu^2P_2[-1]$ is the kernel of
$$
 \bigoplus_{j=0}^2 X^{j+1} I_1 \longrightarrow X I_2 ,
 \qquad I_i=\nu P_i .
$$
Indeed $I_2=X^{-2}(R,0)$ has the presentation by $X^{-2}P_2$ with kernel $\bigoplus_{j=0}^2 X^{j-2}P_1$. Applying $\nu$ and shifting gives the displayed map. On top it sums the inclusions $X^{j-1}R\to X^{-1}R$, and the bottom of the target is zero. Thus at degree zero there is the line $u_2=0$, from degree one on the whole plane, and the bottom starts at 1 with forms $f_a$. Right multiplication by $z$ on the presentation carries the $j$th residue to the next, using $z^3$ on wrapping. On the kernel it therefore advances one grade and cyclically permutes the coordinates, and acts by the grade advance below. Quotienting by its $(m-1)$st power gives exactly the intermediate data above. This proves the identification with $\tau^{-1}N_2(m-1)$, including the endpoint maps. Equivalently the composite of the upper arrows of this factor has rank zero precisely when $3\mid(m-1)$.

The three angles for general $m$ are $2(m-2T),m-2T,0$. Thus these are HN factors whenever the range is covered by §§3–4. In any global slicing with the elementary assignments the same conclusion holds for **all** $3\le m<2T$. The latter is conditional on global existence. The reversal at $2T$ by itself does not establish stability on the other side.

## 7. Scattering at the first wall

There is a direct test against the proposed Toda amplitudes. It gives a caution about identifying stability with a physical selection rule.

Use quantum node numbers. Every row in §4 or §5 uses levels $j,m$ at nodes $1,2$ respectively, allowing interchange. In $G_2$ we have $m=p+1-3j$, $s=s_2=1/3$. In $F_4$ we have $m=(p+2)/2-j$, $s=s_2=1$. Write $\xi=T\theta/(i\pi)$ for the scattering variable. The positive separation of the two factors in the new chamber in either case is
$$
        \boxed{\ x_*=\frac{j+ms-w}{2}\ },\qquad 0<x_*<\frac1{2e}.
$$
Indeed the gaps of §§4–5 are respectively $(p+2-T)/6$ and $(p+2-2w)/4$ in these units. The same opening applies to different Coxeter translates, including the last triality row after accounting for its $[1]$.

**Conditional result.** With the [singlet scalar of the earlier calculation, equation (2)](singlet.md) and symmetric string fusion, with no extra CDD factors, $S_{1_j,2_m}$ has a simple pole at $\xi=x_*$. It is the first positive singularity and there is no zero between it and the origin. Its sign in the conventional direct channel is
$$
                 -i\operatorname{Res}_{\theta=i\pi x_*/T}S_{1_j,2_m}(\theta)<0 .
$$
This concerns the meromorphic amplitude associated with the labels. It assumes neither that both external levels are physical nor that their state spaces have a positive inner product.

**Proof from the blocks.** Put $z_0=(w+1)/2$ and $(y)=\sin(\pi(\xi+y)/(2T))/\sin(\pi(\xi-y)/(2T))$. For the first two nodes read $(V_k)_{12}$ from §3. Its terms $x^a$ give the following pairs $(k,a)$.
$$
 \begin{aligned}
 G_2 &: (0,0),(1,1),\\
 F_4 &: (0,0),(1,1),(2,1),(2,2),(3,2),(4,3).
 \end{aligned}
$$
In the soliton endpoint convention the extra factors are $[h_1-h_2+(k+1)w]D_2$. Passing to the first singlet centres subtracts $w/2=h_1-h_2$. There is no further division on the short first leg. Thus for each pair use $u=(k+1)w+a/e$ and $y=u+\ell s$, $0\le\ell<1/s$. In particular the triple string starts at $u$ and has centre $u+s$. The first-level product for this pair telescopes to
$$
 \prod_\ell
 \frac{(y+z_0-s/2)(y-z_0+s/2)}
      {(y+z_0+s/2)(y-z_0-s/2)}
 =\frac{(A+1)(A+w+1)}{(A)(A+w+2)},\qquad
 A=u-z_0-s/2 .
$$
Each parenthesis on the right denotes a sine block. Multiply over shifts of $\xi$ in the sum of two centred strings, of lengths $j,m$ and steps $1,s$. Their extreme shifts are $\pm R$ with $R=(j-1+(m-1)s)/2$, each occurring once. The first block argument $A$ at $(0,0)$ obeys $A-R=-x_*$. All other shifted arguments are at least $s-x_*>x_*$ and the largest is $T+x_*$, by the list of pairs. Hence no $2T$ image interferes. The unique nearest argument is from a denominator block. Its numerator sine vanishes at positive $\xi=x_*$, giving the simple pole of the amplitude. On the other side of the wall the corresponding small positive argument gives a zero.

The shifts come in opposite pairs, so $S(0)=1$ by unitarity and the four-block formula for any unpaired central term. The scalar stays real and positive until this first pole. Its residue in $\xi$ is therefore negative, and conversion to $-i\operatorname{Res}_{\theta}$ multiplies it by $\pi/T$. For the crossing-symmetric neutral amplitude the reflected pole at $T-x_*$ has the opposite sign. This leaves the crossed interpretation open.

[Direct computation](../soliton_bootstrap_scripts/stability/full_blocks.py) expands the untelescoped product, takes orders with rational exponent pairs and evaluates both sides of each pole at 85-digit precision. All 72 cases pass the sign and scaling checks. See [calculation](../soliton_bootstrap_scripts/stability/full_blocks.py). Here are the values of $-i\operatorname{Res}_\theta$ in order of increasing $j$.

| Case | $x_*$ | Residues |
|---|---:|---|
| $G_2,\ w=\sqrt{17},\ p=12$ | 0.105114 | $-0.01509,-0.01130,-0.01284,-0.05236$ |
| $F_4,\ w=\sqrt{14},\ p=6$ | 0.129171 | $-0.03676,-0.03123,-0.03676$ |

The categorical crossing correctly locates the moving pole. If one imposes positive direct-channel residue, **stability in this category is insufficient**. No conclusion about exclusion in a nonunitary imaginary-coupling theory follows from this sign alone.

## 8. What this generalises and what remains open

There is already mathematics of non-simply-laced stability by folding. For example [Qiu and Zhang](https://arxiv.org/abs/2310.02917) describe “the space of fusion-stable stability conditions for certain ADE Dynkin quiver”. The question here is different. Inverting $z^e$ gives the ADE cover, but kills every module considered in the finite ranges. In particular the wall and the four families in §4 would disappear. Keeping the grading makes the parameter continuous through
$$
     \tau^r\simeq X^{-b}[-1],\qquad
     r\frac{\pi w}{T}+b\frac{\pi}{eT}=\pi .
$$
The same translated strings can therefore change the order of their angles while their extension spaces remain fixed. The result gives a finite-support realisation of this mechanism for both lacing numbers. I have not established priority.

Three distinctions matter for the bootstrap.

1. The grading interval measures internal support. The physical rapidity strip is specified separately by the coupling. The block filtration is independent of the interval. HN compatibility has been proved only in the ranges specified here.
2. In §2 the free factors are available as well as the torsion factors. Sorting them for arbitrary complexes of lattices, and controlling all later crossings of the torsion factors, remain open. At fixed coupling the finite results do not constitute a global Coxeter-equivariant stability condition.
3. The new objects are forced by a mathematical stability problem. A physical interpretation needs a separate test of their scattering amplitudes. Here the sign test in §7 separates stability from the requirement of a positive direct-channel residue. It does not explain the pole by a Coleman–Thun diagram or prove a physical spectrum.

**Checks.** [check.py](../soliton_bootstrap_scripts/stability/check.py) verifies the period matrices, phases, support data and the triality extension calculation. See its [calculation](../soliton_bootstrap_scripts/stability/check.py). [finite.py](../soliton_bootstrap_scripts/stability/finite.py) checks the double-edge wall independently and tests the $E_6$ example by subobjects and the Euler form. See the [finite checks](../soliton_bootstrap_scripts/stability/finite.py). The proofs above are algebraic. The bounded computations are cross-checks.
