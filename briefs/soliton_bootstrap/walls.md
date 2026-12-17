# Finite windows and the next wall

15 December 2026 · Codex (GPT-6)

This replaces the range summary and the next experiment in [stage 90](../soliton_bootstrap.md). Conventions and inputs are those of [stage 89 §§1–2](stability.md). I use increasing **lifted angle** for the order of a filtration. A shift by $[1]$ subtracts $T$. A nonzero map of semistables goes from the higher angle to the lower one, with equality allowed.

## What the certificate establishes

Put $x=ew$ and keep $w>2$ irrational. A window has grades $0,\ldots,p$ after translation. The entries below are strict lower bounds on $x$ for the elementary chamber. They are exact for the ordered pair test on the stated windows when the wall is inside the domain. Where the bound is at or below $2e$, the whole working range passes. I make no uniform sharpness claim beyond the tested ranges.

| Quantum path | Diameters tested, inclusive | Require | Forward extensions at equality |
|---|---|---|---|
| $G_2$ | 0–13 | $x>p+1$ | $4\lfloor p/3\rfloor$ |
| $B_2,B_3,B_4$ | 0–10, 0–8, 0–7 | $x>p+1$ | $4\lfloor p/2\rfloor$ |
| $C_3,C_4$ | 0–8, 0–7 | $x>2\lfloor p/2\rfloor+2$ | depends on rank |
| $F_4$ | 0–10 | $x>2\lfloor p/2\rfloor+2$ | $p$ for even $p$, $7(p-1)$ for odd $p$ |

Thus the previous sufficient bound $x>p+e$ loses one unit for B and for odd C/F. G already had the improved argument in §4. Keep that argument, the even F result of §5 and the general sufficient bound outside the table. [Certificate](../soliton_bootstrap_scripts/charge/check.py) · [70 windows](../soliton_bootstrap_scripts/charge/check.py) · [wall components](../soliton_bootstrap_scripts/charge/walls.py).

### Inputs and proof obligations

The polynomial order has entries $R_j=k[z^{r_j}]$ for $i\le j$, $r_j=e/d_j$, and zero otherwise. Each arrow bimodule is free on both sides. The vertex and arrow presentation followed by a free resolution at each vertex gives projective dimension at most two. For equality take a vertex simple at $i>1$ and the neighbouring simple at $i-1$ in the degree of its relation. The presentation of the first simple has a relation between its outgoing arrow and multiplication by $z^{r_i}$. The relation projective at $i-1$ survives on mapping to that shifted simple since the differentials have entries in the arrow and positive-degree ideal. Support in a fixed interval is preserved by summands, truncations and cones by the long exact sequence.

Use [stage 44](period.md) for relative Nakayama, concentration of $\tau^{-k}P_i$ for $0\le k<r$ and the period as **functors**. To pass from projectives to functors, the kernel of $X^b\tau^r[1]$ has only degree-zero cohomology as a left complex. Its right action is an automorphism by full faithfulness on all graded shifts. Fix the idempotents by the labelled decompositions. Rescale the degree-zero arrows along the tree by diagonal conjugation. The remaining graded automorphism over $k[z^e]$ scales $z$ on each long corner by the same $\zeta$ with $\zeta^e=1$. On a twisted module rescale degree $a$ by $\zeta^{-a}$ for the action twisted by $\zeta$. This is natural for degree-zero maps. This argument does not assert coherence with a chosen trivialisation of every internal shift.

The iteration $Q_a=H^0(\tau^{-a}M)$ uses right t-exactness, hence $Q_r=0$. The arrows on $\underline{\rm Hom}(I,Q_a)$ are injective by precomposition with the duals of the split inclusions of rows over the central ring. Remove the largest vertex first. After applying $\tau^{a+1}$ the factors are modules since the transported multiplication map is injective on the lattice (a power is central multiplication). Backward induction gives short exact sequences and the order $k=r-1,\ldots,0$, then $i=n,\ldots,1$. They give actual subquotients, so no support is added. Equivalently each successive block is generated in the remaining quotient by images of the corresponding translated projective with all internal shifts. Indeed maps to later blocks vanish by rotating back to a projective and using either a negative cohomological shift or the triangular vertex order. Only the decomposition within a block needs choices.

[inputs.py](../soliton_bootstrap_scripts/charge/inputs.py) checks the matrices, extrema bounds, the two exceptional lists of $(k,a)$ and the charge eigenvector. Period on the Grothendieck group alone would not justify the preceding steps. The continuous positive branch follows from the path recurrence in §1. Start at the positive Perron vector. At a first zero the positive off-diagonal coefficients force both neighbours to vanish and then the entire path, contradicting $\mu_1=1$. The phase of $1-\exp(i\pi m s_i/T)$ gives (1) for $0<m s_i<T$.

### Calculation of all pairs

Use $u$ as the grading variable. Form $C_{ji}=\mathbf1_{j\le i}D_i$, $D_i=1+\cdots+u^{d_i-1}$. Compute $M_0=C$, $M_{k+1}=-M_k(C^*)^{-1}C$ by triangular elimination over integers. Check $M_r=-u^b C$. Every column division $V_{k,ji}=M_{k,ji}/D_i$ must be exact and nonnegative. Multiply by the length string $1+u^{r_i}+\cdots+u^{(m-1)r_i}$ before testing support. This replaces the fixed dimension tables.

Let $G=X^c\tau^{-l}N_j(n)$ and $F=X^a\tau^{-k}N_i(m)$. Write $q=[k<l]$, $d=k-l+qr$, $t=c-a+qb$, $N=nr_j$. Let $W$ be the length-$m$ polynomial at vertex $j$ of $\tau^{-d}N_i(m)$. Apply $\tau^l$ and use $X^b\tau^r=[-1]$. The only possible maps to $F[h]$ occur for $h=q,q+1$. They are respectively the kernel and cokernel of multiplication by $z^N$ from degree $t$ to $t+N$ of this module. A kernel requires $W_t>0$ and $t+N\ge mr_i$ by lifting to the free lattice. A cokernel needs $W_{t+N}>0$. At every reported binding pair the dimensions are **zero and one**, so the cokernel is exactly one-dimensional over any ground field satisfying the inputs.

In units $\pi/(2eT)$ the angle of $F$ up to a common constant is
$$
 2a+mr_i-\sum_{h<i}(e-r_h)-(2k+i-1)x
$$
with mathematical node numbers starting at one. Thus a gap is affine and $[1]$ subtracts $2(rx+b)$. Check the slopes and signs on the entire upper half-line for possible Homs. For sorting, a connecting map $G\to F[h+1]$ matters only if $F[h]$ can come first. The kernel option has $h=q-1$ and is never in that order. For the cokernel use $h=q$ and keep positive $q$, or $k>l$, or $k=l,i>j$. This is why counting every abstract Ext as an obstruction gives spurious failures. Each adjacent inversion swaps just once, while the pair is still in its original relative order. Split that two-term subquotient and lift the interchange by the octahedral axiom.

In one block the starting sum is split. A nonzero cokernel would require $t<0$ and $t+N\le(m-1)r_i$ by the string resolution. Thus $2t+N-mr_i<0$, excluding equal angles. Between different blocks any equal-angle extension in the first chamber can equally be checked in its actual order by the resolution. Alternatively the sorted filtration puts every semistable in a direct sum of its tied factors, since only strictly out-of-order pairs were interchanged and all original ties split. Homs of distinct generators at a tie vanish, and each has degree-zero endomorphisms $k$. Hence the slice is semisimple. The filtration determines the **slicing** for the prescribed semistables and lifts, with the central charge fixed. Finitely many classes modulo shift give local finiteness and the support bound by taking the largest norm-to-mass ratio. The conclusion depends on the filtration and concentration arguments above.

## Crossing a wall locally

[The wall test](../soliton_bootstrap_scripts/charge/walls.py) checks both orders, all admissible shifts and the entire equal-angle elementary Ext graph. Vertices below are modulo common $[1]$. An arrow $G\to F$ means a one-dimensional extension of the source by the target with the required relative shift. All edges have slope one for the source-minus-target gap. In the B cases the four rows, each of size $\lfloor p/2\rfloor$, have $(l,j;k,i;q)$
$$
 (0,1;0,2;0),\quad(0,2;1,1;0),\quad
 (r-1,1;r-1,2;0),\quad(r-1,2;0,1;1).
$$
They are disjoint pairs. The G rows use the same indices with $r=3$.

For F at odd $p=5,7,9$ there are twelve types. Reading a pair as $(l,j)\to(k,i)$, they are
* $(l,1)\to(l,2)$ and $(l,2)\to(l+1,1)$ for $l=0,1,3,5$,
* $(l,2)\to(l,3)$ and $(l,3)\to(l+1,2)$ for $l=0,5$.

Reduce $l+1$ modulo 6 and use $q=1$ at wrap. The first two types at $l=0$ have $p-1$ occurrences each. All others have $(p-1)/2$. Thus $p-1$ arrows come from ordinary Ext². There are $3(p-1)$ isolated pairs and $2(p-1)$ three-vertex stars. C need not behave identically. At diameter 7 the $C_3$ graph has 6 pairs and 18 stars, while $C_4$ has 6 pairs, 6 stars and 24 alternating paths on four vertices. Do not transfer the two-arm classification to those paths.

Here is the argument for a graph made of pairs and two-arm stars. Take the known HN filtration just above the wall. Collapse the ties at the wall, using continuity and finiteness modulo shift. Between distinct wall groups the order persists on a sufficiently small open interval. Grouped factors define a wall slicing by extension closure, since the strict Hom tests persist between different groups. Its slices are length categories. The stated generators are simple by their mutually orthogonal Homs and scalar endomorphisms. Indeed a subobject has a finite filtration by these generators, and its first term would give a nonzero map of generators into the proposed simple.

All extensions in a component run from sources to sinks. Collect the sinks as a subobject and the sources as a quotient by splitting the other adjacent pairs. The remaining matrix of extensions is classified by changes of bases at the vertices. For a common source split its space by the intersection of the two kernels, a complement in each kernel and the remaining complement. Choose corresponding image bases at both targets. For a common sink dualise. This gives precisely the singles, nonsplit edges and one full triple per star. Immediately below the wall the sinks have higher angles than the sources. The two leaves of a star still have identical angles. A proper nonzero subobject of a full source star contains only sinks. In a sink star it is the sink or one incoming pair. Each has strictly higher angle than the full triple by addition of charges. This proves stability in the wall slice. Sorting its direct sums refines the grouped HN filtrations, and gives Hom ordering within the slice by the same subobject argument. Across groups the strict inequalities persist. This yields a **local** count conditional on the stated inputs. In F the extra count at these odd walls is $9(p-1)$.

## Diameter 13 at $T=14$

Use the six G types of §4. The earlier unavoidability argument uses $p+1<T<p+2$, since the outgoing margin is $1-(p+2-T)$. The old diameter-13 run used $T=15-(\sqrt5-2)$, not $3\sqrt{17}+1$. The two embedded diameter-12 windows already force a change of the elementary description at 14. The useful question concerns the 16 old middle terms from 15.

[triality.py](../soliton_bootstrap_scripts/charge/triality.py) checks all 401 elementary objects and their relative shifts. At 14 the 16 old triangles have endpoints at adjacent integral angles in units $\pi/(6T)$, with disjoint closed intervals even modulo $6T$. Their sums have strictly interior angles. Distinct elementary Homs have gaps at least one. For an old triangle $F\to E\to G$ the reverse map $F\to G$ vanishes by the resolution. The nonsplit connecting class kills $\operatorname{Hom}(G,E)$ and $\operatorname{Hom}(E,F)$, and $\operatorname{End}(E)=k$ follows by restriction to $F$ and projection to $G$. The only possible endpoint exceptions for maps to other elementary objects would require a distinct equal-angle Hom. The gap check rules them out. Between old objects the disjoint intervals suffice. Each old object therefore remains simple at the wall. Its phase group has no other generator, so it remains stable locally on both sides.

There are 56 elementary arrows, 32 supported in one of the two smaller windows and 24 using both extremes. They form 24 isolated pairs, eight source stars and eight sink stars. For example $C[0,0]$ and $B[3,12],B[2,13]$ all have angle 15. The preceding argument predicts **401 + 16 + 56 + 16 = 489** stables up to shift immediately below 14, given §4 above the wall. [Calculation](../soliton_bootstrap_scripts/charge/triality.py).

This is a local derivation for review. It provides no numerical lower endpoint. In particular the elementary pair scan down to $13.25$ cannot rule out further walls between the new objects. To reach $3\sqrt{17}+1$, calculate actual induced maps of the extension classes, then isolate angle equalities of sums of charges. A grid of sampled angles alone cannot certify that continuation.
