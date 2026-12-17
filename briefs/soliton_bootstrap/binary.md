# Two resonant simples and the missing summand

15 December 2026 · Codex (GPT-6)

**Result.** The complete interval profiles of [95](intervals.md) suffice for the binary problem, given the diagram, its grading and the bar operation. There is a constructive way to pass from the one-sided rule to **all grades and all simple labels**. It needs just the exchanges that append a single site to a KR string, plus commuting prefixes. Section 2 gives the recursion. It uses no input table of graded characters. Its cost can grow quickly.

For a much smaller geometric calculation I find evidence that the missing summands come from **maximal-dimensional** families of maps that are generic on each input separately. The dimension condition matters. A triple-contact example below refutes the rule that keeps every separately dominant component. For two-letter inputs with multiple internal contacts on the exceptional covers the proposed test reduces to a gcd of minors. It gets all 1,165 ordered $E_6$ cases of span at most nine right, and all relative positions for the $D_4$ shape. This geometric shortcut is a conjecture beyond the comparisons.

**Scope.** Work at generic deformation in one integral ADE component. Keep the covering vertices even when two vertices have the same ordinary dimension. The interpretation of the graded product as a normalized braid uses the [binary comparison](graded-braid.md), its [orientation correction](orientation.md) and [degree conventions](degrees.md). Transfer to a matched twisted component uses the [folding comparison](fold.md) with the [audit](transfer-audit.md). These remain research inputs. The physical order also requires a specified angular lift and scalar. No existence or stability claim for the trial incoming composites is made here.

## 1. The two outputs on the $f_4$ cover

Use $E_6$ with chain $1-2-3-4-5$ and $6$ attached to $3$. Write $L(X)$ for the simple of highest label $X$, a multiset of sites $i[p]$. Take

$$
 X=6[0]+3[7],\qquad Y=3[3]+3[7].
$$

Each input is the **highest** simple of a double contact. Adding the four forward constituent orders gives three. Passing to the two simples leaves **one**. Starting from their interval profiles, [profiles.py](../soliton_bootstrap_scripts/binary/profiles.py) and [binary.py](../soliton_bootstrap_scripts/binary/binary.py) give the following normalized product. Each row has multiplicity one. The values in [profiles.py](../soliton_bootstrap_scripts/binary/profiles.py) agree with the independent character calculation of [52](collision.md).

| Degree | Highest label | Dimension |
|---:|---|---:|
| $1$ | $2[2]+4[2]+2\cdot3[7]$ | 1,038,666,504,681 |
| $1$ | $3[3]+3[5]+3[7]$ | 674,794,692 |
| $0$ | $X+Y$ | 798,859,188,036 |
| $0$ | $4[2]+3[5]+5[5]+3[7]$ | 5,919,662,034 |
| $0$ | $2[2]+1[5]+3[5]+3[7]$ | 5,919,662,034 |
| $0$ | $1[3]+5[3]+6[4]+1[5]+5[5]+3[7]$ | 18,719,652,744 |
| $-1$ | $6[0]+1[5]+3[5]+5[5]+3[7]$ | 89,284,896,324 |

Thus the two forward summands have total rank $1\,039\,341\,299\,373$. The reverse order is also one, with one summand of rank $89\,284\,896\,324$. The dimensions over all grades sum to $275639\cdot7103655$. These are algebraic dimensions, obtained without building a matrix on this space.

Here is the geometry in the path bases of [incidence.py](../soliton_bootstrap_scripts/binary/incidence.py). The internal directions on $Y$ and $X^*$ are $(1,a)$ and $(1,b)$. The cross map has coefficients $(u,v,w)$. Its equations are

$$
 \begin{pmatrix}
 0&a&1\\0&b+1&b
 \end{pmatrix}\begin{pmatrix}u\\v\\w\end{pmatrix}=0.
$$

The independent generic kernel is the $u$ line. It yields the first forward label. For $ab-b-1=0$ there is also a free $v$, with $w=-av$. The gain of one dimension pays exactly for the condition on $a,b$. Both families have dimension three on this chart. On the second, $b=1/(a-1)$, so either input by itself is still generic. The ranks of the general map on that family give the second label. The normalized order stays one. Taking the largest kernel dimension would give two.

## 2. How to multiply arbitrary inputs using one-sided data

### Conventions and required input

Use $v^2=t$ and the positive commutation convention of [Fujita–Hernandez–Oh–Oya, §3 and Theorem 3.7](https://arxiv.org/pdf/2101.07489#page=17), “there exists a unique element” with the bar and triangular conditions (S1)–(S2). Use increasing slots for standards. For background on presentations see [Hernandez–Leclerc, introduction and Theorem 7.3](https://webusers.imj-prg.fr/~david.hernandez/grothendieck_hall6.pdf), “t-boson relations between generators of copies sitting at adjacent integers”. The calculation here uses fundamental letters at their actual slots. I make no priority claim.

For adjacency $G$ put $C_k=0$ for $k\le0$, $C_1=1$ (identity matrix), and $C_{k+1}=GC_k-C_{k-1}$ for $k\ge1$. Continue this recurrence even beyond the Coxeter number $h$ for the skew form. For $x=i[p]$, $y=j[q]$ and $d=q-p$ set

$$
 N(x,y)=(C_{d+1}-C_{d-1}-C_{1-d}+C_{-1-d})_{ij}.
$$

Extend bilinearly. By contrast the normalized elementary order $f(x,y)$ is $(C_{d-1})_{ij}$ only for $2\le d\le h$ and vanishes elsewhere. Let $F_x=L_t(x)$, $e(W)=\prod_{w\in W}^{\nearrow}F_w$ and $n(W)=\sum_{\alpha<\beta}N(w_\alpha,w_\beta)$ in that same increasing order. The standard is $E(W)=v^{-n(W)}e(W)$. Break ties by vertex. Bar fixes the letters, inverts $v$ and reverses multiplication.

If the inputs are given as two interval profiles $I$, first recover each label separately. At each vertex $i$ sum the multiplicities of intervals containing $p$ in steps of two to obtain $B_{ip}$. Then
$$
 B_{ip}=\sum_{j,s} f(i[p],j[s])\,X_{js}.
$$
The first coefficient at $s=p+2$ is the identity, so solve in descending slots. This uses the full profiles on a common slot origin, as in [95, §3](intervals.md). It does not use just the orders of the two inputs against each other.

### The short relations

For $q-p\ge2$ let $r=p+((q-p)\bmod 2)$, and put
$$
 B=\sum_{s=r,r+2,\ldots,q-2} j[s],\quad A=B+y,\quad
 H=B-j[q-2]+\sum_{k\sim j}k[q-1].
$$
In this section $K_B=L_t(B)$ and $K_A=L_t(A)$. The needed relations are
$$
\begin{split}
 K_D F_x &=v^{2N(D,x)}F_x K_D\quad(D=B,A),\\
 K_B F_y &=v^{N(B,y)}\big(K_A+v^2 L_t(H)\big).                 \tag{1}
\end{split}
$$

Here is a derivation from the one-sided comparison. The strings and $x$ are prefixes of the same window. Both orders against $x$ vanish in either direction. For instance in the map calculation the internal matrix in the string has invertible consecutive entries. A row into the string can only hit the last site, a column out of it only the first. The relevant boundary gaps are at most one or nonpositive. A graded product with only degree zero commutes up to the indicated skew power by bar. For the order formula for strings see also [Cao–Fujita–Murakami, Theorem 6.27, (6.9)–(6.10)](https://arxiv.org/pdf/2609.08781#page=64), “a refinement of [FO21, Conjecture 6.7]”.

For $B$ followed by $y$, the equation $\gamma A_{B^*}=0$ kills the columns before the last by induction from the first because consecutive entries are units. The remaining path at gap two is the one-dimensional socle path. Its only nonzero probe rank deducts the root centred at $j[q-1]$. Thus the order is one and the leading label is $H$, once. This is precisely the single-string case of [95](intervals.md), or [46](morphism.md). The real-factor property used here is consistent with [Kang–Kashiwara–Kim–Oh, Theorem 3.12(i)](https://arxiv.org/pdf/1404.4125#page=19), “has a simple socle and a simple head.” The reverse order is zero.

For clarity, there is no hidden degree-zero term in (1). In the expansion of $K_B$ in standards every lower coefficient belongs to $v^2\mathbb Z[v^2]$. Any deducted root
$$
 \alpha_{i,s}=i[s-1]+i[s+1]-\sum_{k\sim i}k[s]
$$
has centre $s\le q-3$, since its latest endpoint must be covered by an original site. Hence $N(\alpha_{i,s},y)=0$ by the recurrence for $C$. Appending $y$ leaves every lower coefficient strictly positive in degree after the top normalization. The triangular change back to simples preserves that property. With largest degree one in $t$, the one leading label exhausts the correction. This argument only invokes the graded comparison on the one-sided products in (1).

### Eliminate the unknown crossing

Define $D_{yx}=F_yF_x-v^{2N(y,x)}F_xF_y$. Multiply by $K_B$ on the left and use (1) twice. The two $K_A$ terms cancel exactly. What remains is

$$
 \boxed{K_B D_{yx}=v^{N(B,y)+2}
        \left(L_t(H)F_x-v^{2N(A,x)}F_x L_t(H)\right).}          \tag{2}
$$

The right side only uses slots $p,\ldots,q-1$. This is the useful reduction in range. Recover $D_{yx}$ by exact triangular left division in this shorter window.

* For any dominant label lower than $x+y$, the earliest and latest deducted root centres force subtractions at their two outer endpoints. Only $p,q$ can cover those subtractions. Both are exhausted. All surviving sites are strictly inside $(p,q)$. In particular for gaps zero or one the tail is empty. The top word has already cancelled by the choice of skew power.
* Use the height $\lambda(W)=\sum_{i[p]\in W}\lambda_i$, with $(2-G)\lambda=2\mathbf 1$. Every deducted root decreases height by two. The highest word of $K_B e(Z)$ is $B+Z$ with coefficient a single power of $v$ from the elementary swaps and $-n(B)$. Different $Z$ give distinct highest words.
* In the current residual on the right of (2), take any word of maximal height, remove the multiset $B$ and divide its coefficient by that unit. Subtract the corresponding multiple of $K_B e(Z)$ and repeat. Existence follows from (2) in the graded ring, uniqueness from the preceding highest-word observation. No larger gap is needed in this division.

Now straighten arbitrary raw products by replacing adjacent inversions with the skew-commuted pair plus $D_{yx}$. Each correction lowers height. A swap with no correction lowers the inversion count at fixed height. Together with induction on the slot span this gives a terminating recursion.

### Recover the simple and multiply

Once the swaps on a window are known, compute
$$
 R=\overline{E(W)}-E(W)=v^{n(W)}\,\operatorname{straight}(W^{\rm rev})-E(W).
$$
Write $E(W)=L_t(W)+\sum_Z c_Z L_t(Z)$. Each $c_Z\in v^2\mathbb Z[v^2]$. For a maximal-height term $e(Z)$ in $R$, multiply its coefficient by $v^{n(Z)}$ to get $g=\bar c_Z-c_Z$. Thus $c_Z=-[g]_{>0}$. Subtract $gL_t(Z)$ from $R$, and $c_Z L_t(Z)$ from the original standard. Repeating to zero recovers $L_t(W)$. Every recursive simple in this step has smaller height. The argument establishes the reconstruction given (1) and bar triangularity, independently of any geometric prediction below.

For arbitrary $X,Y$ straighten and divide out simples by highest word again to form

$$
 v^{-N(X,Y)} L_t(X)L_t(Y)=\sum_{Z,d}a_{Z,d}\,v^{2d}L_t(Z).        \tag{3}
$$

Under the binary comparison, $d_+=\max\{d:a_{Z,d}\ne0\}$ is the forward order and the leading image is $\bigoplus_Z L(Z)^{\oplus a_{Z,d_+}}$. Reverse uses the bottom row and negates its degree. A scalar of signed order $s$ adds $s$ to every degree, hence preserves the first nonzero image. These statements are about the image as an affine module. They do not specify an embedding matrix or the overall Laurent coefficient. The [implementation](../soliton_bootstrap_scripts/binary/binary.py) checks parity, skew symmetry in the bar step, positivity in (3), exact division and support. [Reproduction and tests](binary-checks.md) include contacts with more than two sites per input.

## 3. A geometric rule and a counterexample to a weaker rule

Use travel order for paths in the mesh algebra $\Pi$, with the sum of length-two backtracks zero at each vertex. Write $\Pi_d(j,i)$ for paths of length $d$ from $j$ to $i$, with zero space outside $0,\ldots,h-2$. Star acts on vertices by the longest-element involution. On the two lists of sites $Y$ and $X^*$ choose independent internal matrices $A,B$. The entry from slot $u$ to slot $v$ is a path of length $v-u-2$ at the indicated vertices. Form the map
$$
 \begin{split}
 \Phi_{X,Y}(A,B):\quad
 \bigoplus_{i[p]\in X,\, j[s]\in Y}\Pi_{h+p-s}(j,i^*)
 &\longrightarrow
 \bigoplus_{i[p]\in X,\, j[s]\in Y}\Pi_{h+p-s-2}(j,i^*),\\
 \gamma&\longmapsto A\gamma-\gamma B .
 \end{split}                                                      \tag{4}
$$
Use every copy of a repeated site. This is the ADE specialization of [46](morphism.md). For each $k,t$ precompose $\gamma$ by the paths from $k$ of lengths $s-t$ to the $Y$ sites. The output spaces are paths of lengths $h+p-t$ to the $X^*$ sites. Call the rank $r_{kt}$. The resulting label is
$$
 Z(\gamma)=X+Y-\sum_{k,t} r_{kt}\alpha_{k,t-1}.
$$

**Proposed rule for the tested shapes.** Let $n$ be the generic nullity of (4). Consider the incidence variety of $(A,B,\gamma)$ with $\Phi\gamma=0$. Retain components which project dominantly to each presentation separately and have dimension equal to the dimension of the joint base plus $n$. Predict order $n$ and one copy of $L(Z(\gamma))$ at a general point of each retained component. The equality of this dimension with the largest separately dominant dimension is verified below for the two-letter shapes. For longer words both the dimension bound and the multiplicity prescription need testing. Use (3) if those hypotheses have not been settled.

**Reason for the dimension condition.** On a rank stratum of codimension $c$ where the nullity rises by $k$, the incidence has dimension relative to the generic family
$$
                         k-c.                                    \tag{5}
$$
Indeed it is a vector bundle on each constant-rank stratum. A component satisfying separate dominance can lie over a proper subset of the joint base. The determinant in §1 has $k=c=1$. In the next example $k=1,c=2$.

### Two triple contacts

Take $X=3[0]+3[6]$, $Y=3[2]+3[8]$. Each internal space has dimension three. Work on the charts $(1,a,x)$ and $(1,b,y)$. The path reduction in [stress.py](../soliton_bootstrap_scripts/binary/stress.py) leaves two free entries and the following three-column block.
$$
 M=\begin{pmatrix}
 0&-1&a\\1-x&1&x\\b&-y&0\\-1-b&0&1-y
 \end{pmatrix}.
$$
It has generic rank three. For a nonzero kernel, on the generic chart the last entry of the vector is nonzero. Scale it to one. The vector and remaining constraints are
$$
 \left(-\frac{a+x}{1-x},a,1\right),\qquad
 b=-\frac{a}{a+x},\qquad y=\frac{1}{1-x}.
$$
The projection onto the second pair is dominant too, since $x=1-1/y$ and $a=-bx/(1+b)$. Over open sets in each input there are precisely the zero solution of this block and a line over the graph. Closing the nonzero solutions gives a separate component since the first family has this entire block zero. The graph has codimension two. Including the two free entries, the dimensions are six and five.

The graded product decides the issue. Its **only** degree-two summand is
$$
 L(2[1]+4[1]+6[1]+2[7]+4[7]+6[7]).
$$
The smaller component gives $L(3[2]+3[4]+3[6])$ with coefficient $6t+t^{-1}$. It is absent at the leading order. The forward rank is $74\,122\,237\,998\,250$. Both [straightening](../soliton_bootstrap_scripts/binary/scan.py) and the [character computation](../soliton_bootstrap_scripts/binary/stress.py) agree on all 109 labels. Thus the separately dominant criterion that works for the Leclerc families would overcount here when used alone. The number $k-c$ correctly warns against including this term at the top. It does not by itself calculate its coefficient.

### Why the small test reduces to minors

Consider top simples of two-letter contacts of internal order at least two. In $D_4$ there is one such shape, the central gap four. In $E_6$ there are twenty of order two and two of order three, counted with oriented vertices and up to translation. The internal dimensions equal those orders. On the open set where each internal arrow is nonzero its scale is absorbed by a basis change on one of the sites. Thus the base is a product of two projective spaces of dimensions one or two. The chart with first coordinate one on each side meets every separately dominant component.

Let $r$ be the generic rank of (4). For $r>0$ take the gcd of its nonzero size-$r$ minors and discard factors depending on only one presentation. For $r=0$ take the empty list. The remaining irreducible factors detect exactly the divisors where the kernel grows and both projections are dominant. A mixed hypersurface on the chart has dense projection to each side, as follows by treating its equation as a nonconstant polynomial over the field of the other side. In the calculations each mixed factor is linear in at least one variable over the other variables, so irreducibility persists over $\mathbb C$.

The following are finite checks over rational function fields in [atlas.py](../soliton_bootstrap_scripts/binary/atlas.py) and [incidence.py](../soliton_bootstrap_scripts/binary/incidence.py).

* In all cases there is at most one mixed factor and it occurs to the first power. Along it the nullity rises by exactly one. This also follows by localizing at the divisor and taking the Smith form. Locally at its generic point elimination leaves a single equation $g z=0$ up to units. Both top components occur with reduced generic structure.
* When one base is a projective line, separate dominance permits codimension at most one. When both bases are planes and $r\ge2$, in every one of the 19 relevant cases there is a nonzero size-$(r-1)$ minor depending on at most one input. On any separately dominant stratum it stays generically nonzero. For $r\le1$ the same bound on the jump is automatic. Consequently $k\le1$ there and (5) excludes codimension two from the top dimension.
* This proves the component count **for (4)** on this list. Only the identification with the leading braid image is conjectural. The labels in the predictions use ranks over the function field with a fresh indeterminate for every free kernel coordinate. Neither the minors nor the rank profiles were classified by random specializations.

## 4. Crossing gives a check independent of the dimension rule

Write $\Sigma X=\sum_{i[p]\in X}i^*[p+h]$, and $m(X,Y)=\sum_{x\in X,y\in Y}f(x,y)$. Denote the forward normalized order by $o(X,Y)$. Then the **loss of order under projection** obeys
$$
 \boxed{m(X,Y)-o(X,Y)=m(Y,\Sigma X)-o(Y,\Sigma X).}              \tag{6}
$$

**Braid derivation.** Use the dual with evaluation $M\otimes M^\vee\to\mathbf1$ and coevaluation $\mathbf1\to M^\vee\otimes M$, in the increasing-slot pole convention. Its label is $\Sigma X$ for $M=L(X)$. One can fix the direction on a fundamental by the singlet quotient at the positive gap $h$. Duality reverses the tensor word, carries each fundamental to this dual and takes the highest finite-weight factor to the highest finite-weight factor of the dual word. The unique such simple has the product label, giving the claim for any $X$.

For $M=L(X)$, $N=L(Y)$, bend the two $M$ lines of the normalized braid $R$ by
$$
 N\otimes M^\vee
 \xrightarrow{\mathrm{coev}\,\otimes1}
 M^\vee\otimes M\otimes N\otimes M^\vee
 \xrightarrow{1\otimes R\otimes1}
 M^\vee\otimes N\otimes M\otimes M^\vee
 \xrightarrow{1\otimes\mathrm{ev}}
 M^\vee\otimes N .
$$
As a linear operation on entries it is an isomorphism over the local ring by the two zigzag identities. It therefore preserves the lowest valuation of the entries. The rotated spectral ratio is inverted up to a fixed shift, a change of local parameter by a unit. At generic relative displacement this map is the rotated normalized braid for $(N,M^\vee)$ times a scalar, by simplicity.

That scalar multiplies over all pairs of highest-word constituents. To see this, realize both simples as highest quotients of cyclic words and move the two words through each other by the pair braids. The product preserves the highest line with coefficient one. Over the generic relative parameter it descends to the normalized braid by naturality of the universal intertwiner, whose scalar on that line is removed. Rotation of the word diagram factors into the rotations of its crossings in reverse dual order, by cancellation of adjacent evaluations and coevaluations. The quotient on $M$ becomes an inclusion on $M^\vee$, and naturality of the same normalized word maps on the rotated side follows by comparing the highest lines of the inclusion and quotient. Equivalently one can take the highest constituent as a subquotient throughout. The top finite-weight lines survive all these projections. Thus the scalar is the product of the elementary rotation scalars. At one crossing its signed pole order is $f(x,y)-f(y,\Sigma x)$ by the linear isomorphism just proved. Adding yields (6). This argument uses rigidity and generic word factorization, independently of the binary grading comparison. Bending a line can change the rank of a linear map. Equation (6) transfers orders only.

**Mesh derivation.** Let $\nu$ act on paths by the Nakayama automorphism of the Frobenius trace in degree $h-2$. In the two examples nondegeneracy follows directly by multiplying complementary paths, [rotate.py](../soliton_bootstrap_scripts/binary/rotate.py). On vertices $\nu$ acts by star. Pair opposite rectangular matrices by this trace and the usual matrix trace. A target entry of (4) pairs with a path from $i^*$ to $j^*$ of degree $s-p$, exactly a source entry for $(Y,\Sigma X)$. With $\eta$ such a source,
$$
 \operatorname{Tr}((A\gamma-\gamma B)\eta)
   =\operatorname{Tr}\big(\gamma(\eta\nu(A)-B\eta)\big).
$$
Thus the rotated equation with internal matrices $B,\nu(A)$ is the negative transpose, with zero rows and columns included. Its source has dimension $m(Y,\Sigma X)$, while the original source has dimension $m(X,Y)$. Their ranks agree for every choice of the presentations. This proves the counterpart of (6) for the nullity prediction. The rank drops, codimensions and separate dominance conditions are also preserved. This explains the pairing of all the predicted extra components in the finite lists.

The braid and mesh arguments compare different objects. In particular neither asserts that partial transpose of an image can be computed from its abstract list of simple summands.

## 5. What was tested

### $g_2$ on $D_4$

Take centre 2, leaves 1, 3, 4. Put $D_r=2[r]+2[r+4]$ and $P_r=1[r]+3[r]+4[r]$. Each $L(D_r)$ has dimension 707. Put $X=D_0,Y=D_s$ and take $s\ge0$ even. Negative $s$ are covered by the reverse column after translation. A row with order zero describes the first nonzero coefficient at a regular point. Each plus sign inside a label means multiset addition.

| $s$ | Forward order | Forward labels, one copy each | Forward rank | Reverse order |
|---:|---:|---|---:|---:|
| 0 | 0 | $2D_0$, $D_0+2[2]$ | 499,849 | 0 |
| 2 | 2 | $P_1+P_5$ | 156,800 | 1 |
| 4 | 3 | $D_2$ | 707 | 0 |
| 6 | 1 | $2[0]+P_5+2[10]$, empty label | 353,650 | 0 |
| 8 | 2 | $2[0]+2[6]+2[12]$ | 24,331 | 0 |
| 10 | 1 | $2[0]+2[14]$ | 841 | 0 |

At $s=2$ the reverse label is $2[0]+P_3+2[6]$. For $s>0$ with reverse order zero the reverse label is $X+Y$. For $s>10$ no elementary contacts remain in either direction, so the normalized braid is invertible and the product simple in the graded computation. Indeed its normalized degree is then zero throughout. As the blocks are separated and increasing, the standard triangularity argument of §2 applies to products of the two simples, since the distance between their supports exceeds two. The leading labels and orders through $s=8$ are in [G.jsonl](../soliton_bootstrap_scripts/binary/scan.py) and [incidence.py](../soliton_bootstrap_scripts/binary/incidence.py), and $s=10$ is in [stress.py](../soliton_bootstrap_scripts/binary/stress.py).

In particular the singlet at $s=6$ is in the **leading** image beside a simple of dimension 353,649. Here $\Sigma D_0=D_6$. Rotating the square reduces the calculation of the order to $3-2+0=1$ in (6). The different ranks on the two sides demonstrate the caution following (6).

### $f_4$ on $E_6$

I enumerated the 22 internal shapes above, shifted them against one another in one parity component, and quotiented by simultaneous translation only. A span is largest slot minus smallest slot. There are 593 unordered pairs through span nine including 21 diagonals, giving 1,165 ordered cases. These are the direct integer products in [F.jsonl](../soliton_bootstrap_scripts/binary/scan.py), with both directions checked by [scan.py](../soliton_bootstrap_scripts/binary/scan.py). The full comparison with (4) gives

| Generic order | One leading label | Two leading labels |
|---:|---:|---:|
| 0 | 78 | 99 |
| 1 | 601 | 30 |
| 2 | 307 | 0 |
| 3 | 50 | 0 |

All leading multiplicities are one. The calculation over function fields matches the order, the generic label, every extra label and the multiplicities. The [character comparison](../soliton_bootstrap_scripts/binary/crosscheck.py) separately checks every coefficient through span eight. No graded character data enter the straightening recursion.

For the full finite list with **at least one possible forward cross entry** there are 5,908 positions. A position with no forward column has order zero by the constituent bound. The following are predictions from (4), listed individually with separate checks for order and image in [F-evidence.csv](../soliton_bootstrap_scripts/results/F-binary.csv).

| Predicted order | One leading label | Two leading labels |
|---:|---:|---:|
| 0 | 61 | 108 |
| 1 | 1,929 | 128 |
| 2 | 1,959 | 51 |
| 3 | 1,145 | 3 |
| 4 | 430 | 0 |
| 5 | 89 | 0 |
| 6 | 5 | 0 |

There are 145 predicted splits of span at most ten and 145 of span 16–22. Rotation interchanges these ranges on the split list, allowing simultaneous translation and diagram conjugation. All 145 in the first group pass a graded check, including [all 16 at span ten](../soliton_bootstrap_scripts/binary/boundary.py). Thus (6) also checks the **orders** for the second group. The [rotation check](../soliton_bootstrap_scripts/binary/rotate.py) covers a total of 2,794 orders by direct grades, rotated grades or empty rotated source. There remain 3,114 other orders from the geometric model alone. [The full audit](../soliton_bootstrap_scripts/binary/verify.py) records 149 of the 290 split images checked directly, including the four far-side products below. The other 141 split images are predictions.

Let $J_r=2[r]+4[r]$. These wider examples are from [stress.py](../soliton_bootstrap_scripts/binary/stress.py). A dash in the second label column means the empty label, giving a singlet.

| $X$ | $Y$ | Order | Generic label | Extra label | Dimensions |
|---|---|---:|---|---|---:|
| $3[0]+6[7]$ | $6[3]+3[10]$ | 2 | $J_1+J_9$ | $6[3]+6[5]+6[7]$ | 19,171,520,940 and 46,267 |
| $3[0]+3[4]$ | $3[12]+3[16]$ | 3 | $3[0]+3[8]+3[16]$ | — | 49,248,116,049 and 1 |
| $3[0]+3[4]$ | $3[10]+3[16]$ | 3 | $3[0]+J_7+3[16]$ | $6[5]$ | 1,743,397,412,421 and 79 |
| $3[0]+3[6]$ | $3[12]+3[16]$ | 3 | $3[0]+J_9+3[16]$ | $6[11]$ | 1,743,397,412,421 and 79 |

For instance in the order-two example the full matrix after suppressing zero rows is
$$
 \begin{pmatrix}0&1&a&0\\0&-b&-1&0\end{pmatrix}.
$$
The two outside columns give the generic order, while $ab=1$ frees the third coordinate. At order three in the dual example the mixed factor is $a-b$ and the extra image is one-dimensional. Omitting a small summand based on relative rank would miss it.

Rotating §1 and translating down three slots gives $3[0]+3[4]$ against $6[9]+3[16]$. Here [partner.py](../soliton_bootstrap_scripts/binary/partner.py) checks the graded product directly. The mixed equation is $ab+1=0$. The order stays one, and the two summands are
$$
 L(3[0]+6[5]+1[6]+5[6]+3[16])\ \oplus\ L(1[2]+5[2]).
$$
Their dimensions are $540\,712\,487\,889$ and $729$. Thus both sides lose two orders but the crossed image has rank $540\,712\,488\,618$.

### A test with three sites on each side

Add $1[p]$ to $X$ of §1 and $5[r]$ to $Y$, for $p=1,3,5$ and $r=1,3,7$. In each input the three sites form a connected tree of contacts, with one simple edge and one double edge. Independent vertex scalings normalize one nonzero coefficient on each edge. One direction parameter remains on each side. [trees.py](../soliton_bootstrap_scripts/binary/trees.py) constructs (4) for these triples. The determinant test, recursion (2) and graded characters agree in [all nine products](../soliton_bootstrap_scripts/binary/trees.py), including the two extremal images in opposite directions.

For $(p,r)=(1,1)$ the forward matrix is
$$
 \begin{pmatrix}0&a&1&0\\0&0&0&a-1\\0&b+1&b&-1\end{pmatrix}.
$$
The pure factor $a-1$ cannot give separate dominance. The mixed factor $ab-b-1$ survives. The forward order is one and the two labels of §1 each gain $1[1]+5[1]$. Their dimensions become $669\,154\,271\,886\,126$ and $491\,925\,330\,468$. The reverse order is two with a single label. If only $r$ moves from 1 to 3, the forward matrix gains the row $(0,0,1,0)$. This kills the mixed component on the chart of separately generic inputs. There is then just one label at the same order, $1[1]+2[2]+4[2]+5[3]+2\cdot3[7]$. Thus the presence of a split in a two-site subpair does not guarantee a split after projection onto larger simples.

## 6. From the normalized braid to an angular pole

Use the highest-word lift and scalar hypothesis of [23](angular.md) and the endpoint array in [94](ground.md). All angular numbers below multiply $i\pi/T$, with $w=4\pi/\beta^2-1$, physical $q=-e^{-i\pi w}$, $T=6w+3/2$ in F and $3w+1$ in G. Slots increase towards lower angular shifts. In a checked physical matrix the high leg comes first.

For F, put $U=79,\ Z=3732$. In the notation $[r]V$ for a shifted constituent, take the highest simples of the words
$$
 X:\ ([r_X+k/2]U,[k/2]Z),\quad
 Y:\ ([r_Y]Z,Z),\quad
 r_X=7w/2+1/4+m/2,\quad r_Y=2w+n/2 .
$$
All three parameters $k,m,n$ are integers. The vertices are fixed under the fold. The shifts by half-periods leave the affine labels in §1 unchanged. The four cross gaps in coordinates $dw/2+\ell/4$ are
$$
 (3,1+2(m-n+k)),\quad(7,1+2(m+k)),\quad(-4,2(k-n)),\quad(0,2k).
$$
Count crossed starts reached minus direct ends passed, in the same translate class. Use scalar inversion for a negative angular difference and zero scalar order at coincidence. Add the four signed scalar orders to **one**, the normalized order. For example at $(1,0,0)$ the two $U,Z$ gaps have $(d,\ell)=(3,3),(7,3)$. Both have one crossed start and no direct end passed. The negative gap uses inversion at $(4,-2)$, giving zero. The common $Z$ sites now have positive difference $1/2$, giving one crossed start at $(0,2)$. This last contribution would be lost if a common affine site were always treated as exact angular coincidence.

[angular.py](../soliton_bootstrap_scripts/binary/angular.py) checks the following values and the displacement of the mass centres at $w=\sqrt{17}$. For the latter check the mass ratio is $m_Z/m_U=2\cos((w+1/2)\pi/(2T))$. The centre of a word is $T/\pi$ times the argument of its sum of constituent mass phasors. All internal angles are in $(0,T)$ and all cross differences have magnitude below $T$.

| $(k,m,n)$ | Signed scalar orders | Largest physical order | Centre difference |
|---|---|---:|---:|
| $(0,-2,-1)$ | $0,0,0,0$ | 1 | 0.245244 |
| $(0,-1,0)$ | $0,0,-1,0$ | 0 | 0.089172 |
| $(0,0,-1)$ | $1,0,0,0$ | 2 | 0.424401 |
| $(1,-1,0)$ | $1,0,0,1$ | 3 | 0.589172 |
| $(1,0,0)$ | $1,1,0,1$ | 4 | 0.674401 |
| $(0,3,1)$ | $0,-1,-3,0$ | $-3$ | 0.118001 |

The first two reproduce [52](collision.md). A negative largest order means a common zero. The same two simple labels describe the first nonzero coefficient in every row. For the fourth-order pole it is the coefficient of the inverse fourth power, with no assertion about the ordinary residue.

For G take the central 29 at both sites of each word. In the $s=6$ row of §5 put $r_X=2w+m/3,\ r_Y=2w+n/3$. Give $X$ shifts $3w+k/3+r_X,\ 3w+k/3$ and $Y$ shifts $r_Y,0$. At the same $w$, the choices $(-22,0,0),(0,-22,0),(0,-22,-1)$ give orders one, two and three, respectively, with positive centre differences in the strip. The singlet persists in the leading image. See [angular.py](../soliton_bootstrap_scripts/binary/angular.py). All these tests concern subquotient lifts. They give no particle or Coleman–Thun assignment on their own.

## 7. Research status

* **Correct given the stated one-sided inputs.** The elimination (2) reconstructs the full graded multiplication from prefixes. One can therefore compute arbitrary binary products from the interval data, including multiplicities, with the graded-to-braid and folding comparisons stated at the start.
* **Wrong in general.** A single independently generic cross map misses the second summand in §1. Keeping every separately dominant component overcounts for the two triple contacts in §3. Maximizing the kernel dimension over coincidences already gives the wrong order in §1.
* **Open.** The dimension restriction (5) explains exactly which components the determinant calculation sees for the tested shapes. The remaining problem is to derive the top multiplicities from the geometry without computing (3). A useful next test is to allow three or more sites on each side, where a rank jump of two on a locus of codimension two could contribute, and to compare leading multiplicities with local intersection multiplicities. A divisor-only argument cannot settle that case.
