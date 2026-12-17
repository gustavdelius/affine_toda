# Characteristic cycles and the finite-slice morphism

15 December 2026 · Codex (GPT-6)

**Verdicts.** Correct for the bound below in the common adapted ADE slice, with the same grading and categorical comparison as [54](slice.md) and stage 52. The proposed proof of equality for every pair on a tame slice is in tame.md. Unclear for equality in wild type. Wrong for uniqueness of the leading output in general, as already shown by [52](collision.md). A necessary geometric condition survives. These are referee derivations subject to review, with no priority or physical spectrum claim.

## Dictionary and result

Use a common ordinary Dynkin slice, including an ordinary ADE cover when Naoi's comparison with the twist applies. Write $X_0,Y_0$ for the modules of $Q_0$ corresponding to the two spectral labels $X,Y$ via their sums of AR vertices. Here $Q_0$ goes from high to low in the height function, the degree $p$ increases along the repetition arrows, $\tau$ lowers it by two and $[1]$ adds $h$ with star. Use the **opposite** quiver $Q$ for KLR orbit geometry, with modules $M=DX_0,N=DY_0$ for vector space dual $D$. Write $\beta,\gamma$ for their dimensions. Put $h_Q(M,N)=\dim\operatorname{Hom}_Q(M,N)$, $e_Q$ likewise for $\operatorname{Ext}^1$, and $\langle\beta,\gamma\rangle=h_Q-e_Q$, with $(\beta,\gamma)$ the symmetrized form.

Let $C_M,C_N$ be the closures of the conormal bundles to these orbits, viewed as components of the preprojective variety. Use $H(A,B),E(A,B)$ for Hom and first Ext dimensions over $\Pi$ for **independently generic** points of components $A,B$. For the ordered KLR convolution of the self-dual simples of $M,N$, let $j$ range over the degrees of all simple constituents and $j_0$ be the unique degree of the spectral sum $X+Y$, with grading variable raising degree by one. Then
$$
\begin{split}
j_0&=e_Q(M,N)-h_Q(N,M),\\
-H(B,A)&\le j\le H(A,B)-(\beta,\gamma),\\
p(X,Y):=\dim{\cal V}(X,Y)&=j_0+H(C_N,C_M).
\end{split} \tag{1}
$$
Here $A,B$ can be **any** components of the respective singular supports of the input ICs, while the third identity uses the principal components. The kernel $\mathcal V$ is exactly [46](morphism.md), with the given direction. In particular by the extreme-grade order dictionary in 54
$$
 o(X,Y)=j_0-j_{\min}\le p(X,Y),\qquad
 o(X,Y)+o(Y,X)\le E(C_M,C_N).
$$
The reverse bound follows by swapping blocks. In fact $p(X,Y)+p(Y,X)=E(C_M,C_N)$. At equality in the forward order, **every** leading label $Z$ satisfies
$$
                     C_M*C_N=C_U\subset SS(IC_Z),                \tag{2}
$$
where $U=X+Y-Cv$ from the generic map of 46, interpreted on the opposite quiver. Thus $U$ can only be a degeneration of $Z$ in that quiver, allowing equality. This holds simultaneously in every orientation under the canonical parametrization. If $C_U$ occurs in no other singular support, the leading population is isotypic. Neither multiplicity one nor even presence of $U$ when other ICs have this component follows just from (2). Further, if the upper bound is saturated, $H(B,A)\ge H(C_N,C_M)$ for every such pair, with $A*B$ likewise forced into each extremal output support whenever equality holds.

### Label and grading checks

Take the source-adapted word $\mathbf i$ of $Q_0$ in [Naoi, Lemma 5.1.4 and Theorem 5.3.3](https://arxiv.org/pdf/2101.03573#page=24). His standard convolution is in increasing word index, cf. §4.2, “Then $S(m)$ is isomorphic to the head of $\bar\Delta(m)$.” [Fujita–Hernandez, Theorem 4.5 and Prop. 7.8](https://arxiv.org/pdf/2402.13544#page=52) use decreasing indices in the standard product, and identify the canonical label by “$\mathrm{IC}(d)=\mathrm{IC}(\mathcal O(d),\mathbf k)$”. Take their word to be $\mathbf i$ in **reverse starred** order. Its root list is exactly reversed since $w_0\alpha_{i^*}=-\alpha_i$. It is source-adapted to $Q$: reverse the sequence of height drops and negate the heights, applying star. The final heights before this operation were $\xi_{i^*}-h$ by the slot count in Lemma 5.1.4, giving initial heights $-\xi_i+h$ afterwards. Both standard products thus use the same ordered roots. To identify the simples without any braid-operator ambiguity, induct on total root height. All multiroot standard heads agree since each factor is already identified. At a positive root only one simple remains unassigned on each side. This gives the same label at that root too. Changes of sign in the KLR defining polynomials are harmless by simultaneous rescaling of the crossings for each ordered pair of distinct colours. Thus the top spectral label corresponds to the split orbit in $Q$.

Use Droschl's $\mathrm{Hyp}^+$ with the **first** block scaled by $t$, defined by compact pushforward after ordinary restriction. By Braden this equals the ordinary pushforward after exceptional restriction in [54](slice.md) with the **second** block stable. Put $s=\sum_i\beta_i\gamma_i$. The moving dimensions for positive and negative weights are $a=s-\langle\gamma,\beta\rangle$ and $b=s-\langle\beta,\gamma\rangle$. For a perverse coefficient in degree $n$ of $\mathrm{Hyp}^+$ the KLR grading is
$$
                      j=n-\langle\beta,\gamma\rangle .
$$
Indeed the concatenated shifted flags gain $s+b$ in dimension, from the block Grassmannian and the allowed arrows from first to second. In the adjunction computing the concatenation ideal against the full flag object, the smooth projection from the representation space times the Grassmannian gives $[2s]$ on exceptional pullback, followed by exceptional restriction to the triangular locus. Hence the total shift of the Hom complex is $[2s-(s+b)]$, subtracting $s-b$ from degree, as claimed. The coefficient identification uses the flag bimodule argument of 54.

At $M\oplus N$ the attracting and repelling tangent spaces **of the orbit** have dimensions $s-h_Q(N,M)$ and $s-h_Q(M,N)$. The support of its IC along the fixed locus is in the orbit closure and the split orbit is open there. Over the open split pair the attracting fibre inside this closure lies entirely in that orbit, since any point degenerates to the split one upon contraction and an orbit in its own boundary is impossible. The extensions in this fibre split. For example, equality of middle-term and split Hom dimensions from the quotient implies the identity lifts. Thus the fibre is the linear space of coboundaries. Compact pushforward of the shifted constant sheaf contributes once in perverse degree
$n_0=2(s-h_Q(N,M))-(2s-h_Q(N,M)-h_Q(M,N))=h_Q(M,N)-h_Q(N,M)$.
Subtracting the Euler shift proves the first equality of (1). As a sign check, $Q:i\to j$ and $M=S_i,N=S_j$ gives $j_0=1$, with the open indecomposable IC in degree zero and forward pole one.

## Droschl's bound applied to ADE

[Droschl, 2608.29312, Theorem 5.4](https://arxiv.org/pdf/2608.29312#page=30) proves this estimate in type A including the equality condition “If equality holds on the right, then $C_2*C_1\subseteq SS(IC(O,\mathbb C_O))$.” Here are the details of why the proof works on every finite ADE diagram. Use [his filtered comparison in Appendix B, Lemma B.1](https://arxiv.org/pdf/2608.29312#page=37), where “Let $X$ be a complex vector space with a linear $\mathbb G_m$-action of weights $0,1,-1$.” Finite ADE has finitely many orbits and connected stabilizers (units in an endomorphism algebra), so that the moment-zero variety is the finite union of their closed conormals. Equivariance puts all singular supports there. ICs lift to pure Hodge modules, and the associated graded of the underlying filtered D-module is Cohen–Macaulay of dimension $\dim X$ as used by Droschl on p.31.

For $A\times B$ in the singular support of the fixed coefficient, nonzero perverse degree $n$ forces nonzero Tor in degree $a-n$ of this associated graded against the repelling subspace of $T^*X$, over a generic fixed pair $(x,y)\in A\times B$. Write $d$ for the dimension of the intersection of the repelling fibre there with $SS(IC_Z)$. Each contributing component of the intersection near that generic pair has dimension at most $\dim X^0+d$ because the diagonal projection of the moment equations still vanishes, and $A\times B$ is already a whole fixed moment-zero component. The repelling subspace has codimension $a+b$. The Koszul complex turns Tor of index $k$ into Ext of index $a+b-k$ up to determinant. Cohen–Macaulay vanishing below codimension $a+b-d$ therefore gives $a-n\le d$.

The full repelling fibre in the moment variety consists of extensions $0\to y\to z\to x\to0$ with chosen vector-space splitting, a linear space of dimension $s-H(A,B)+E(A,B)$. The first two terms are the splitting coboundaries. One has
$E(A,B)=H(A,B)+H(B,A)-(\beta,\gamma)$
by counting the complex of splittings, off-diagonal doubled arrows and moment equations: the first kernel is Hom and the last cokernel is the dual Hom in reverse by the trace pairing. Consequently
$$
 a-n\le s-H(A,B)+E(A,B),\qquad b+n\le s-H(B,A)+E(A,B),
$$
the second inequality using Verdier duality and the opposite cocharacter. Substitution gives precisely (1). Equality on the left of the $j$-bound forces the entire repelling fibre into $SS(IC_Z)$ since the fibre is irreducible. Saturate by base change and take closure. This gives $A*B$ by [Aizenbud–Lapid, Theorem 3.1](https://arxiv.org/pdf/2103.12027#page=7), whose construction uses “all possible extensions of $x_1$ by $x_2$” over a suitable generic open.

## Why the path kernel computes the projected generic extension

Fix generic conormals $x=(M,\xi_M),y=(N,\xi_N)$. A preprojective extension is specified by its off-diagonal arrows $\phi$ on $Q$ and $\psi$ on the opposite arrows. For fixed $\phi$, the linear equation for $\psi$ is a moment equation. Its linear part is the transpose under trace of the usual quiver coboundary on maps $N\to M$. Solvability requires precisely the vanishing against $f\in\operatorname{Hom}_Q(N,M)$ of
$$
                 \langle\xi_M,\phi f\rangle-\langle\xi_N,f\phi\rangle.
$$
Indeed on an arrow $i\to j$ the two contributions are the traces of $\xi_{M,ji} f_j\phi_{ij}$ and $\xi_{N,ji}\phi_{ij} f_i$, with the **compositions through $M$ and $N$ respectively**. Equivalently the first displayed pairing means pushout to $M$ by $f$, the second pullback along $f$ to $N$, with paths read in travel order. These functionals descend to $\operatorname{Ext}^1_Q(M,N)$ since conormals kill coboundaries. The kernel in $f$ is precisely $\operatorname{Hom}_\Pi(y,x)$, because vanishing against all $\phi$ imposes compatibility with each reverse arrow. Therefore the space of liftable underlying extensions has dimension
$$
 e_Q(M,N)-h_Q(N,M)+H(C_N,C_M).
$$

To compare the maps themselves, dualize back to $Q_0$ and write compositions now in usual function order. Put $\Gamma:Y_0\to X_0[1]$ for the extension. A conormal in $D\operatorname{Ext}^1(Z,Z)$ is an arbitrary $A_Z:\tau^{-1}Z\to Z$ by derived Serre duality. Vanishing of the two trace terms against every $f:X_0\to Y_0$ is equivalently
$$
                 \Gamma A_Y-A_X[1]\tau^{-1}(\Gamma)=0
                 \quad\text{in }\operatorname{Hom}(\tau^{-1}Y_0,X_0[1]).
$$
This follows by naturality of the Serre pairing with $\operatorname{Hom}(X_0,Y_0)$, evaluating $f[1]\Gamma$ against $A_Y$ and $\Gamma f$ against $A_X$. The usual choice of sign of the derived shift can be absorbed in the independent generic target data. In mesh paths the internal entries have degree $v-u-2$, the cross entries $h+p-s$, and the target shift stars the vertices. Translation adds two to both ends of a path and the shift only changes the target matrix by an invertible change of generic coordinates. This is exactly the ADE version of 46. In particular no extra quotient by homotopy or by a diagonal orbit is taken.

The space of preprojective extension cocycles surjects linearly onto this kernel. Over generic pairs it has constant rank. A generic extension therefore projects to a generic kernel member. Its underlying middle term on $Q_0$ has type $U=X+Y-Cv$ by the triangle and mesh inversion in [37, (2)](geometry.md). The orbit of its dual is dense in the projection of $C_M*C_N$, proving $C_M*C_N=C_U$.

## Relation to the proposed socle formula

[Lapid–Mínguez, Conjecture 5.1](https://arxiv.org/pdf/2111.05162#page=17) asks that “$\pi(C_1*C_2)$ is a subrepresentation of $\pi(C_1)\times\pi(C_2)$.” The issue for our forward minimal-grade image is precisely that a component can occur as a **secondary** characteristic component of a different IC. [Droschl, 2612.02107, Theorem 1](https://arxiv.org/pdf/2612.02107#page=2) deals with the rigid first factor in type A, “$\Lambda(\pi_1,\pi_2)=\operatorname{Hom}(C_2,C_1)$”. Here we used the earlier geometric inequality independently of any equivalence to the p-adic categories. The socle and ordered head conventions cannot be interchanged without translating the chosen order. Neither cycle support nor the putative extreme population determines a physical scalar, an orientation of a physical state, or positivity.
