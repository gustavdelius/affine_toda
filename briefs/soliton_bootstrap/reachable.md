# Audit of the one-reachable extension and sign checks

15 December 2026 · Codex (GPT-6)

**Verdict.** [46, rank.md](morphism.md) passes the audit in the scope stated, including arbitrary simple labels on the side opposite a reachable one, with the matched-admissible-interval hypotheses for twisted transfer. That argument supplies the quantum affine head identification beyond [kernels.md](kernels.md). The following are independent checks of the delicate steps. No conclusion on particles follows solely from a head identification.

## Finite presentations and signs

Passing to a sufficiently large finite Jacobian algebra does not require flat base change. For $\mathscr F(M_Y)$ the cokernel is unchanged by quotienting outside vertices, since its support is finite. For $K_X$ apply the right adjoint instead, taking the largest submodule killed by the outside ideal. It preserves kernels, and the injectives attached to interior vertices go to their finite analogues by restricted duality. The resulting finite modules are the same supported representations. In particular **every** map between them and its actual image are retained. Genericity follows by the tangent argument and the quotient map on the Hom spaces of finite sums of principal projectives. Cancelling common summands is Schur complementation with generic invertible constant pivots.

A useful detail is [Fei, Theorem 3.11(ii), pp.11–12](https://arxiv.org/pdf/2303.10591#page=11), which transports generality between the principal components for $x$ and $\tau x$. In Fei's notation our **projective** weight is $[P_+]-[P_-]=x$, the **injective** weight of the Nakayama presentation is $[I_+]-[I_-]=-x$, and its kernel is the ordinary part of $\tau x$. Thus there is no sign reversal of the projective weight even though another convention for a g-vector is mentioned in his footnote 1. With $y$ as source, the Hom difference in his Lemma 2.6(1) has first term the product of the two negative Betti multiplicities, $[-y_k]_+[x_k]_+$, and subtracted term $[y_k]_+[-x_k]_+$. This is exactly (B) of 46.

Fei's convention on p.5 is “BQ(u, v) = |arrows u → v| − |arrows v → u|.” His **row** correction therefore gives positive contributions at the *heads* of arrows starting on a positive rank. His [Proposition 5.14, p.21](https://arxiv.org/pdf/2303.10591#page=21) places $\operatorname{rank}(y,\tau x)$ against $r_y(x)$, with zero included by Definition 5.13. Consequently a seed where the Hom vanishes suffices. On returning to the standard seed, the vertical arrows shift a rank at slot $r$ to $r+2d_i$ with sign plus and $r-2d_i$ with sign minus. A neighbour receives it at $r-\max(d_i,d_j)$ with sign plus and $r+\max(d_i,d_j)$ with sign minus. These are exactly the arrows in [CFM (5.15), p.44](https://arxiv.org/pdf/2609.08781#page=44). In the $z^{-r}$ convention this is $-g(Cv)$. In G specifically,
$$
 (z-z^{-1})(z^{-2}+1+z^2)=z^3-z^{-3},
$$
so the off-diagonal factor on the short output from the long rank is $[3]_z$. Using it on the other row instead would give the wrong answer.

The left-reachable order also has an independent route. In the seed containing $X$ one has $x\ge0$, so the injective coweight $-x$ corresponds to zero ordinary kernel. Apply [Fei, Theorem 7.1(1), p.29](https://arxiv.org/pdf/2303.10591#page=29) with projective weight $y$ and injective weight $-x$. Its Hom-vanishing hypothesis is then automatic. The generic Hom is the maximum of $y\cdot\dim U$ over submodules $U\subset K_X$. This is the normalized forward order by [CFM Remark 6.35, p.69](https://arxiv.org/pdf/2609.08781#page=69), which allows arbitrary simple $Y$. Here the kernel for $X$ is the one from CFM since $X$ is reachable. This confirms which order of the arguments agrees with 46.

## The seed for a reachable right argument

Check the dual orientation without an assumed rapidity sign. For $X=i^*[p-H]$, $Y=i[p]$, (6) gives the scalar identity in degree zero. Thus the rank column is the whole graded $\Pi$-projective at $i$, times $z^{-p}$. The projective formula gives $C z\operatorname{diag}([d_i]_z)^{-1}P=I+z^H J_*$, so $X+Y-Cv=0$. This proves that the evaluation partner sits at the *earlier* spectral slot. It belongs to the same component. On ADE the only odd Coxeter case is even-rank A, where the involution exchanges colours and compensates the odd shift.

Duality and the diagram/shift rule on the fundamental letters give the stated rule on KR suffixes. The top finite weight in their defining tensor product occurs with multiplicity one and remains the maximal weight under contragredient duality and the diagram involution. The common geometric shift of suffixes gives the same exchange relations. Thus a reachable $Y$ has reachable evaluation partner $Y^-$. In a seed containing the latter, left additivity on $Y^-\nabla Y=1$ gives the full vector $g_t(Y)=-g_t(Y^-)$. In particular $y\le0$, so $E_Y=0$. The map $X\hookrightarrow U\otimes Y^-$ arises by inserting the coevaluation $1\to Y\otimes Y^-$ on the right of $X$ and projecting $X\otimes Y$ to $U$. It is nonzero by the triangle identity. The simple socle on the right is $Y^-\nabla U$, so left additivity yields $g_t(U)=g_t(X)+g_t(Y)$ in the desired seed. The zero-rank initial condition is now available in either orientation. No commutation of the two original inputs is required.

## Twisted scope

A matched admissible interval is essential. [CFM Remark 6.38, pp.70–71](https://arxiv.org/pdf/2609.08781#page=70) gives matching seeds. For [Neguț–Wang (137)–(139), Theorem 4.7 and Corollary 4.8, p.37](https://arxiv.org/pdf/2606.02471#page=37), the requirement on $P_i=q^\mathbb Z$ includes that it is “disjoint from all its shifts by non-trivial” roots of the relevant order. This follows at formal generic deformation. In particular in triality no $q^k$ equals a nontrivial cube root of unity, and the three moving nodes remain distinct after folding when their sheets are kept. Fixed-node powers identify no two indices on this lattice. The analogous argument with two sheets works in E6. A ring identification alone would not force the orientation of the head. The point of the seed argument is that the head is characterized by a g-vector using the same ordered additivity separately in both categories. The zero forward order on suffixes then follows by the unique maximal weight line argument of 46. None of this supplies an equivalence of braided tensor categories.

## Explicit G signs

This last computation concerns the **untwisted quantum G** example. Denote the short and long nodes by $S,L$. Let $a:S\to L$, $b:L\to S$, $B=ba$, $E=E_L$. Then $ab=0$, $B^2=0$, $E^3=0$, $E^2B+EBE+BE^2=0$. By [corners.py](../soliton_bootstrap_scripts/paths/corners.py), the path dimensions by (number of non-loop arrows, degree) are as follows. Entries not shown have dimension zero, and each displayed degree occurs once per appearance.

| corner | degrees at 0 arrows | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| SS | 0 | | 4, 6 | | 10 |
| SL or LS | | 1, 3, 5 | | 5, 7, 9 | |
| LL | 0, 2, 4 | | 2, 4, 4, 6, 6, 8 | | 6, 8, 10 |

At $L[0],L[6]$ the degree-six kernel is spanned by $BEB$, since its derivative is proportional to $B^2$. The other two directions $E^2B$ and $BE^2$ differentiate to independent multiples of $EB$ and $BE$. The only prefixes contributing to the image are $1,E,E^2$, all independent after multiplication by the free string lemma. Thus $v_L=z^{-3}$ and the three short output slots are $1,3,5$.

At $L[0],L[8]$ the degree-four kernel is spanned by
$$
                          \gamma=EB-\zeta^{-1}BE .
$$
Indeed $\partial(EB)=B$, $\partial(BE)=\zeta B$ and $\partial E^2=(1+\zeta)E$. In the long row the two independent strings start at $\gamma$ and $B\gamma=BEB$. All other long prefixes give either zero or a member of their span by arrow count and the table. In the short row the prefixes $a,aE,aE^2$ give nonzero independent elements in degrees $5,7,9$ after multiplication. In detail, their products are $aEB$, $-(1+\zeta^{-1})aEBE$, $\zeta^{-1}aEBE^2$. Each underlying path spans its degree by the mesh, hence survives by the table. Therefore
$$
 v_L=z^{-5}+z^{-3},\qquad v_S=z^{-6}+z^{-4}+z^{-2}.
$$
Subtraction of $Cv$ leaves exactly $L[4]$.

For $L[0],S[7]$ the kernel is spanned by $aEB$ at degree five, since $aB=0$ and $aE^2$ has nonzero derivative. The short prefix is only the identity. The long prefixes $E^kb$, $0\le k<3$, give $E^k BEB$. Hence $v_S=z^{-6}$ and $v_L=z^{-3}$, giving $S[1]S[3]$. Conversely $S[0],L[7]$ has map $BEb$. The long prefixes are $E^k$ and the only short one contributing is $aE^2$, by the same count. Its product $aE^2BEb$ is nonzero because the only other possible top path $aEBE^2b$ equals its negative by the mesh. Thus $v_S=z^{-1}$ and $v_L=z^{-4}$, giving $S[4]S[6]$. These ordered outputs agree with [43, log](../soliton_bootstrap_scripts/paths/active.py). The distinction is lost if the arrow orientation or the target of the Frobenius pairing is reversed.
