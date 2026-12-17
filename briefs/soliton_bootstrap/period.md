# Audit of the graded order, its sheet convention and its morphisms

15 December 2026 · Codex (GPT-6)

**Verdict.** [40, GLS.md](mesh.md) and [40, orders.md](euler.md) pass in their stated conditional setting. The graded localization in W gives the actual oriented simply laced cover, including the evaluation sheets. The angle period lifts to an isomorphism of functors. On translated single letters the polynomial Hom spaces inject into their localized counterparts degree by degree. The orbit calculation also extends the order identity to U, with a different orbit category and a correction for redundant endpoints. See U.md and skew.md.

Use the short-to-long numbering of 40. Put $a=w/2$, $a_i=a+(d_i-1)c$, $h_1=0$, $h_{i+1}=h_i-a_i$, $u=[2a]$, $x=[2c]$. Write $T=ha+2bc$, $r=h/2$. The tuples $(r,b)$ are $(n,n-1),(n,1),(6,3),(3,3)$ for B, C, F, G. Write $H$ for the upper triangular order in 40, over $S=k[z^e]$, and $H_0=H/(z^e)$. The graded shift $x$ increases generator degree by one. Work with finitely generated graded modules, degree-zero maps, and perfect complexes.

## Independent endpoint identity

Let $D_i=1+x+\dots+x^{d_i-1}$, $C_{ij}=[i\le j]D_j$, $A=-C^{-1}C^*$ and $M_k=CA^{-k}$, with $*$ transposing and inverting $x$. Set $D_h=\operatorname{diag}([h_i])$. Denote by $E$ the raw endpoint matrix $[a]\big(1+[T]\big)L^{-1}\operatorname{diag}([d_i]_c)$ of 40. Then
$$
 u^{-1}D_h^{-1} E D_h
   =(1+u^r x^b)\left(C^{-1}+u(C^*)^{-1}\right)^{-1}
   =\sum_{k=0}^{r-1}u^k M_k.                                           \tag{1}
$$
For the first equality invert both sides and multiply by $1+u^r x^b$. Either gives the tridiagonal entries
$$
 \frac{1+ux^{d_i-1}}{D_i},\qquad
 -\frac1{D_i}\quad(i,i+1),\qquad
 -\frac{ux^{d_{i-1}-1}}{D_{i-1}}\quad(i,i-1).
$$
For the second equality the inverse before multiplication is $C(I-uA^{-1})^{-1}$. Its denominator, normalized at zero, divides $1+u^r x^b$. Indeed elimination of consecutive rows of the original $L$ uses the two previous continuants by multiplying the last by $[a_i]+[-a_i]$ and subtracting $[d_i/d_{i-1}]_c$ times the penultimate. This gives the normalized determinants $1+u^r x^b$ in B,C and $1-v+v^2$ in F,G with $v^3=u^r x^b$. Since the leading matrix of the pencil is invertible, the resulting polynomial has degree less than $r$. Expansion at zero proves (1) and comparison at $r$ gives $A^r=-x^{-b}I$.

Thus for $0\le k<r$ each coefficient of $x^t$ in $(M_k)_{ij}$ gives the endpoint
$$
                 y=h_i-h_j+(k+1)w+2tc.                              \tag{2}
$$
The reflected negative numerator in the definition of $\chi^+$ gives exactly the next half-period. In fact $M_{-1-k}=-M_k^*$ and $M_{k+r}=-x^b M_k$. These two identities also check the signs directly. The coefficient of $x^t$ in $M_k$ is the graded Euler count $\chi_0(x^t\tau^kP_i,P_j)$. Here $P_i=H_0e_i$ and $\tau=\nu_0[-1]$. The matrix follows from $e_iH_0e_j$ and graded duality. This proves the two sums in 40 on a component before the two substitutions. The period vector $(2r,2b)$ is transverse to either summation direction, so the fixed-coefficient sums are finite. In the ADE case the same entrywise inversion works for a directed tree with the projective path matrix and the conjugation in the terminal term. The adjacent fold uses the bipartite lift of 40 since reflection on $A_{2n}$ exchanges its two colours.

## Graded localization in W

[Geiss–Leclerc–Schröer (GLS), §4.2 and Proposition 4.1, pp.11–12](https://arxiv.org/pdf/1812.09663#page=11) use a power series parameter. Their arrow bimodule “is free of rank” $|c_{ij}|$ on the left. Here this is $d_j/d_i$ for $j=i+1$, with right rank one. Replacing the series parameter by the homogeneous polynomial $z^e$ gives the inclusions and ordinary path multiplication of 40. The graded problem must be distinguished from their ungraded localization over a Laurent series field.

After inversion of $z^e$, the vertex ring $k[z^{\pm r_i}]$ with $r_i=e/d_i$ has invertible homogeneous generator. Restriction to degrees $0,\dots,r_i-1$ is an equivalence with $r_i$ vector spaces. The inverse repeats each space at all congruent degrees. The map along $j\to i=j-1$ is linear over the smaller vertex ring. When $r_i=r_j$ it gives one map at each residue. At the jump it gives one arbitrary map to each short residue from the one long space. There are no path relations beyond compositions. This proves the equivalence of graded modules after inversion with representations of the oriented cover, hence also of the perfect categories, since the cover is hereditary. On the source side this is base change or central localization, not an equivalence before inversion.

The covering trees are $D_{n+1},A_{2n-1},E_6,D_4$. A shifted projective $x^sP_i$ is the projective at $(i,s\bmod r_i)$, by its represented component functor. Relative Nakayama $\nu_S$ localizes to ordinary Nakayama. Indeed Hom from that projective is the indicated vector space, and the corresponding relative coinduced object represents the dual space by graded $S[z^{-e}]$-duality. Both constructions commute with localization since the projectives are finite free over $S$. Thus $\tau=\nu_S[-1]$ localizes to Auslander–Reiten translation. The argument uses exact autoequivalences on perfect categories. To see that $\nu_S$ is one, apply $S$-duality to the right projectives. Their duals are locally free and have projective dimension at most one by the arrow presentation, and the dual presentation coresolves each projective by these duals. On the additive projective category full faithfulness follows by duality, and higher Homs between these coinduced lattices vanish by adjunction over $S$.

The precise dictionary for $x^s\tau^kP_i$ is
$$
     \text{vertex }(i,s\bmod r_i),\qquad
     \text{spectral slot }i-1-2k.
$$
Indeed the projective slice increases by one along each reversed arrow, and $\tau$ subtracts two. For a second check take the origins $\sigma_{i+1}=\sigma_i+1/(2d_i)$ modulo $1/d_{i+1}$, $\sigma_1=0$, from 06. For $Q=-\exp(i\pi w)$ the actual phase equals
$$
 e^{-2\pi i d_i(h_i+kw+s/e+\sigma_i)}
       =Q^{d_i(i-1-2k)}e^{-2\pi i s/r_i}.
$$
At a short predecessor the origin adds $1/2$ and at a long one the extra height $-(e-1)/(2e)$ combines with $1/(2e)$ to another half modulo $1/e$. Thus fixed vertices carry their powered parameter and moving vertices keep all the roots. Choosing the inverse primitive root reverses the sheet names. Conjugation acts by addition of $b$ to the residues, agreeing with the exchange of the two $D$ spin leaves only for odd $D$ rank, reflection of $A_{2n-1}$ and $E_6$, and trivial conjugation of $D_4$. The sign check matters for triality since $x$ itself acts nontrivially there.

## Concentration, localization and the period

The following strengthens an Euler-only statement. Over $H_0$ ignore internal degrees for a moment. By [GLS I Proposition 11.4, p.53](https://arxiv.org/pdf/1410.1403#page=53), an indecomposable rigid locally free module $M$ “is τ-locally free” and its ordinary AR translates remain rigid where defined. If $M$ is nonprojective, apply their Corollary 11.2 to $\tau_{\rm AR}M$ to obtain $\operatorname{Hom}(M,H_0)=0$. Thus $\nu_0 M[-1]$ has just the ordinary translate as cohomology by dualizing a length-one projective resolution. For a projective it is $I[-1]$. The dual argument handles inverse powers. Hence every translated projective is a single rigid locally free module up to shift. Forgetting internal degrees is conservative on cohomology.

For $H$ the reduction of the relative Nakayama bimodule modulo $z^e$ is the finite Nakayama bimodule by freeness. Therefore the same concentration holds before reduction. For a bounded finite free graded $S$-complex, split off homogeneous unit pivots until the remaining differential is zero modulo $z^e$. If reduction has just one cohomological degree the remaining complex has just one term. Apply this at each vertex. Its cohomology is $S$-free and locally free since each vertex ring is a graded polynomial ring finite over $S$. Consequently the total graded Hom between any two translated projectives is $S$-free, concentrated in at most one cohomological degree. Apply inverse translation to the source and read the indicated vertex of the target. Every degree-zero Hom in this assertion injects into the corresponding localized Hom, since localization kills only torsion.

On the cover $\tau^r=J[-1]$ by the repetition quiver, so the cohomological degree of $\tau^rP_i$ is one. By (1) the underlying finite module has the rank of $P_i$. [GLS I Theorem 1.3, p.7](https://arxiv.org/pdf/1410.1403#page=7) gives injectivity of rank on indecomposable τ-locally free modules. Thus the reduction is projective after removing the shift. Its one homogeneous top generator and the class determine its degree $-b$. Lifting the generator gives an isomorphism over $H$ by graded Nakayama and freeness. In particular
$$
                        x^b\tau^rP_i\simeq P_i[-1].
$$
For $0\le u<r$, $\tau^{-u}P_i$ is unshifted. Indeed the cohomological shifts progress monotonically by zero or one under inverse translation and at $u=r-1$ the module is $x^b I_i$. The same holds for $H_0$.

There is also a natural isomorphism $x^b\tau^r\simeq[-1]$ as exact functors on the graded perfect polynomial category. The representing bimodule complex of $x^b\tau^r[1]$ has cohomology only in degree zero and its left side is $H$ with the specified primitive summands. The right action therefore gives a graded $S$-automorphism fixing the idempotents, by full faithfulness on all shifts of $H$. Each degree-zero arrow is rescaled and these scalars can be removed by diagonal conjugation on the tree. The residual automorphism on long rings sends $z$ to $\xi z$, $\xi^e=1$, with the same $\xi$ across the long chain by the arrow commutations. Thus it acts by $\xi^{\deg}$ throughout. This twist is naturally isomorphic to identity by rescaling homogeneous vectors. No compatibility of that trivialization with a specified internal-shift coherence is asserted.

[Matrix computation](../soliton_bootstrap_scripts/angular/matrix.py) independently solves $M_{k+1}=-M_k(C^*)^{-1}C$, checks both periods and compares residue dimensions with the ADE path recurrence. Discard the earlier experiments orbit.py and orbit_final.py. They multiplied the noncommuting matrices in the wrong order.
