# The Ore presentation, generic kernels and the normalized directional order

15 December 2026 · Codex (GPT-6)

**Verdict.** With generic internal matrices the first prediction of [43, (6)](loss.md) follows for **two reachable simple modules** from Cao–Fujita–Murakami (CFM), Theorem 6.24, using the graded equivalence. It also holds in ADE with the dual target vertex. The generic matrix of the second prediction is an actual generic morphism and its divided image rank is the dimension vector of that morphism's image in CFM degrees. This proof does not by itself identify the ordered head of the quantum affine tensor product. The physical interpretation requires further hypotheses.

## Which slots, and which direction?

Use $X=\{i[p]\}$ as a multiset, $Y=\{j[s]\}$ independently. The letter $i[p]$ denotes the fundamental at Drinfeld polynomial $1-q^p z$ in [CFM Remark 5.20 and (5.13), pp.42–43](https://arxiv.org/pdf/2609.08781#page=43). Their interval component has $p\equiv\varepsilon(i)$ mod two, with neighbouring values of $\varepsilon$ differing by $\min(d_i,d_j)$ mod two. The injective row indices are shifted by $d_i$ from this parity. Positive gap refers to $s-p$, second parameter over first. This agrees with their Lemma 5.21.

For comparison with the U Toda lifts of [06](transpose.md) reindex along the diagram starting at the short end. Write $c=(w+1)/2$, $Q=\exp(2\pi i c)=-\exp(i\pi w)$ and $h_i=-\sum_{j<i}(d_j c-1/2)$. The lift $A^k x^n P_i$ of [40](mesh.md) has shift $h_i+kw+2nc$. Its evaluation origin is $(i-1)/2$ mod one. Consequently
$$
 \exp[-2\pi i(h_i+kw+2nc+(i-1)/2)]=Q^{p},\qquad
 p=\sum_{j<i}d_j-2(k+n).
$$
The parity and direction agree exactly. Common shifts give other components. This is an origin comparison in the hypothesized evaluation convention, not a replacement for analytic control on specialization. In particular the quantum parameter is distinct from the auxiliary root $\zeta$. The original Toda F and G cases are W and call for the ADE rule on the covers with the slots in [44](period.md).

## Free presentation and genericity

Use $\mathcal B,\Pi,D,\sigma,\partial$ and the equivalence $\mathscr F$ of morita.md. A shift $\langle k\rangle$ adds $k$ to the degree. Put
$$
 P_X^0=\bigoplus_{i[p]\in X}\mathcal B e_i\langle-p\rangle,
 \quad P_X^-=P_X^0\langle-2\rangle,\qquad
 P_X^-\xrightarrow{\ D I+A_X\ }P_X^0\twoheadrightarrow M_X\to0 ,          \tag{1}
$$
using right multiplication on row vectors. Each free matrix entry is in $e_i\Pi_{p'-p-2}e_{i'}$. Since $\Pi$ is nonnegatively graded all such matrices are strictly slot-increasing. Normal form with powers of $D$ on the right proves injectivity by the highest power of $D$. Division by the monic matrix gives unique constant representatives for the cokernel. Thus as a left $\Pi$-module $M_X=\bigoplus\Pi e_i\langle-p\rangle$ and
$$
                         D_X f=\partial f-\sigma(f)A_X .
$$
This module is finite-dimensional and $t=D^e$ is nilpotent by its nonzero degree.

**The restricted family represents generic presentations.** In the finite-dimensional space $\operatorname{Hom}_{\mathcal B}^{0}(P_X^-,P_X^0)$, vary $A_X$ and the automorphism of $P_X^-$ before (1). The differential at $A_X=0$ and the identity contains all constant terms, and all positive powers of $D$ since an entry $uD^n$ with $n\ge1$ is $(uD^{n-1})D$ and $uD^{n-1}$ has exactly the degree required in $\operatorname{End}^{0}(P_X^-)$. Thus this family with basis changes is dominant. In characteristic zero one can equally use local analytic submersion. Every nonempty invariant Zariski open pulls back to a nonempty open of the space of $A_X$ alone. No assertion that arbitrary presentations have the monic form is needed.

By the matrix units, $\mathscr F(\mathcal B e_i\langle-p\rangle)$ decomposes as
$$
           \bigoplus_{a=0}^{d_i-1} P_{i,p-d_i+2a},
$$
where $P_{i,u}$ denotes the left CFM projective at row $(i,u)$. Indeed its generators in the compressed rows are $V_a$ of old degree $-p-2a$. The source contributes the same list shifted up by two. All entries have the required parity. Apply Nakayama on projectives to put the source at cohomological degree zero and target at one, calling the result $f_X$. The difference $[I^1]-[I^0]$ is
$$
            \sum_{i[p]\in X}\left(e_{i,p-d_i}-e_{i,p+d_i}\right),
$$
precisely [CFM Definition 6.18, pp.59–60](https://arxiv.org/pdf/2609.08781#page=59).

If $L(X)$ is reachable, CFM Lemma 6.23 supplies the rigid minimal complex for this vector. To match the larger terms here, add identities on the common summands. This does not affect the homotopy object or rigidity. Its orbit is dense open by the usual tangent quotient in their Lemma 6.20. In detail, the quotient of the affine Hom space by the infinitesimal action of source and target automorphisms is the degree-one homotopy Hom of the two-term object to itself. Hence (1) with generic $A_X$ produces precisely their rigid complex in the homotopy category. This argument also explains why keeping all constant entries in $A_X$ matters.

## The injective kernel

Use $H=e h^\vee$ in reduced non-simply-laced types and $H=h$ in ADE. Write $i^*$ for the usual involution from the longest element, trivial for B,C,F,G. The finite $\Pi$ has a homogeneous Frobenius functional $T$ supported in degree $H-2$, nonzero on each socle line $e_i\Pi_{H-2}e_{i^*}$. Indeed [Fujita–Murakami Theorem 2.3, p.13](https://arxiv.org/pdf/2109.07985#page=13) gives “a self-injective algebra” and identifies the permutation. The top coefficient of the graded projective series in 43, (2) is the identity in degree $H-2$ by expansion at infinity. In ADE the same projective resolution has numerator $I+z^{H}J$, with $J_{ij}=[i=j^*]$, hence that top coefficient is $J$. Each simple socle line is therefore already accounted for, and no nonzero one-sided ideal can lie in $\ker T$. Denote by $\nu_\Pi$ the graded automorphism specified by $T(ab)=T(b\nu_\Pi(a))$. It sends $e_i$ to $e_{i^*}$.

For B,C,F,G a closed path traverses each edge equally often in both directions since the underlying graph is a tree. Thus $T\sigma=\chi T$ with $\chi=\zeta^{(H-2)/2}$. In ADE put $\chi=1$. In all cases $T\partial=0$ since degree $H$ is absent. Let
$$
                     A_{X'}=\chi^{-1}\sigma\nu_\Pi(A_X)
$$
entrywise, relabelling each $i[p]$ by $i^*[p]$ in $X'$. This is an invertible linear change on the entire parameter space, so respects genericity.

For graded projectives use the Nakayama functor $\mathbb D\underline{\operatorname{Hom}}_{\mathcal B}(-,\mathcal B)$ with all degrees in the internal Hom and restricted vector-space dual. It represents the dual of degree-zero Hom out of each projective and hence corresponds to the CFM Nakayama functor under $\mathscr F$. This follows on a shifted principal projective by evaluating at its generator, then by additivity. There is no need to identify ungraded duals of infinite modules. The map of injectives is surjective since $\underline{\operatorname{Hom}}_{\mathcal B}(M_X,\mathcal B)=0$ by central torsion versus freeness. Its kernel before applying $\mathscr F$ is
$$
             \mathbb D\underline{\operatorname{Ext}}^1_{\mathcal B}(M_X,\mathcal B)
                   \simeq M_{X'}\langle-H\rangle .                       \tag{2}
$$

For the proof take columns in the dual of (1). The map is left multiplication by $D I+A_X$. By division with powers of $D$ on the **left**, Ext has unique constant representatives $b$ in $\bigoplus e_i\Pi\langle p+2\rangle$. Right multiplication by $D$ induces
$$
              [bD]=[-A_X\sigma^{-1}(b)-\partial\sigma^{-1}(b)].
$$
Pair $b$ with the row $g$ by $\sum T(b_xg_x)$. The left $\Pi$-action on $g$ is ordinary multiplication. The graded dual degree is $-|b_x|-p-2=|g_x|-p-H$, where path degrees are unshifted. The adjoint of right multiplication by $D$ is
$$
                   g\longmapsto\partial g-\sigma(g)\chi^{-1}\sigma\nu_\Pi(A_X).
$$
In fact the derivative term follows by applying $T\partial$ to $\sigma^{-1}(b)g$, and the matrix term by moving $A_X$ to the end of the product using $\nu_\Pi$, then applying $T\sigma=\chi T$. This proves (2). In particular the actual generic kernel $K_X=\ker f_X$ is $\mathscr F(M_{X'}\langle-H\rangle)$. This argument avoids assuming the graded twist strictly commutes with degree shifts.

## Order and generic image

Write $\operatorname{Hom}^0$ for degree-zero maps. For two reachable simples, [CFM Theorem 6.24, (6.8), p.61](https://arxiv.org/pdf/2609.08781#page=61) gives the first equality below. Its scope starts “Let M and N be two reachable simple modules”. Using the Nakayama equivalence on finite sums of projectives and (1) gives the second. Apply the dual Hom representation to the last differential computing Ext to get the third equality.
$$
\begin{aligned}
 o(L(X),L(Y))
 &=\dim\operatorname{Hom}_{K^b(\mathrm{inj})}(f_X,f_Y[1])\\
 &=\dim\operatorname{Ext}^1_{\mathcal B,\mathrm{gr}}(M_X,M_Y)\\
 &=\dim\operatorname{Hom}_{\mathcal B}^{0}(M_Y,M_{X'}\langle-H\rangle).
\end{aligned}
$$
A $\Pi$-map in that last direction is a matrix with entries
$$
         \gamma(y,x)\in e_j\Pi_{H+p-s}e_{i^*},
         \qquad y=j[s],\quad x=i[p].
$$
It commutes with $D$ exactly if
$$
                \partial\gamma+A_Y\gamma-\sigma(\gamma)A_{X'}=0 .
$$
Since $A_{X'}$ is independently generic this is [43, (6)](loss.md), with the stated dual-target variant in ADE. The result concerns normalized forward order at formal generic deformation. No cluster reachability of an arbitrary nonreal simple is inferred.

Finally let $M$ be the image of any such matrix, and $R_i(z)=\sum_u \dim M_{i,-u} z^{-u}$. By the same matrix units as before, valid even if $D^e$ acts nontrivially, the series $R_i$ is $1+z^2+\dots+z^{2(d_i-1)}$ times the graded series of $p_iM$. Formula (3) of morita.md identifies
$$
 \frac{z^{d_i} R_i(z)}{1+z^2+\dots+z^{2(d_i-1)}}
       =\sum_r \dim \mathscr F(M)_{i,r}\,z^{-r}.
$$
Consequently the proposed $v$ in 43, (5) is precisely the image dimension vector of a generic map $\mathscr F(M_Y)\to K_X$. The map space itself and the image are transported exactly, including all obstructions from the internal matrices. To deduce a theorem on the quantum affine head still requires the appropriate cluster or monoidal rank statement.
