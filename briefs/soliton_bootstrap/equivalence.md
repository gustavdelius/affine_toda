# A stronger candidate for the current argument

15 December 2026 · Codex (GPT-6)

**Verdict for this extension — proposed proof, requires independent review.** On the full finite-dimensional module categories with the separated spectral support described below there appears to be an **exact, vector-space-preserving equivalence** of the two current actions. One can include arbitrary iterated extensions. No compatibility with the standard coproduct has been proved here. The generic-simple comparison in [currents](currents.md) stands independently of the extension below.

Use the same $g_{ij},m,m_i,\omega$ and NW mode conventions as there. Take the algebraically closed coefficient field of formal generic $q$, with branches chosen via expansions near $q=1$. We can extend constants if necessary. All twists here come from finite ADE diagrams. The two primary references within [Neguț–Wang](https://arxiv.org/pdf/2606.02471) are the triangular decomposition after (44), p.11 (“By construction, we have” $U\simeq U^+\otimes U^0\otimes U^-$), and the link to the folded presentation in §3.5, p.22 (“as in Subsection 2.5”). The quotient setting the two Cartan constants inverse preserves this decomposition with the corresponding quotient of $U^0$, since their product commutes with both root halves by (42), (43). Use (89) to eliminate dependent colors or modes throughout. Proposition 3.7 identifies the folded double with the usual finite-type twisted quantum loop algebra. We do not require positivity or a real form.

## 1. Why mixed relations suffice for finite-dimensional actions

Here a mixed action satisfies (50)–(53) or (89), (92)–(95) only. Assume that its Cartan constants have eigenvalues which are powers of $q$. Generalized eigenspaces are allowed. In the untwisted case take $m=1$. For orbit representatives write
$$
 D_{ij}=\sum_{\ell=0}^{m-1} d_{\sigma^\ell i,j},\qquad K_i=\Phi^+_{i,0},\qquad
 t_i=q^{D_{ii}/2}.
$$
Use the appropriate Cartan current, folded or unfolded. The matrix $D$ is symmetric positive definite. In fact if $P$ is averaging over the diagram automorphism, then $D_{ij}=m(P\alpha_i,P\alpha_j)$, and the orbit averages of simple roots are independent. In particular $D_{ii}$ can be 1 at an adjacent fold, where $t_i=q^{1/2}$. The modes $e_{i,0}, f_{i,0},K_i^{\pm1}$ satisfy the $U_{t_i}(\mathfrak{sl}_2)$ relations after a scalar change of the lowering mode. Indeed the coefficient in (95) at $(0,0)$ has exactly $m_i$ contributing terms cancelling the stabilizer divisor. The $K_i$ eigenvalue ratios for these two modes are $t_i^{\pm2}$.

On a finite such rank-one module any homogeneous map commuting with the raising operator must have nonnegative weight shift if nonzero. For completeness a simple rank-one module with positive-sign eigenvalues is a single string $v,Fv,\ldots,F^n v$ with $K$ acting by $t^{n-2a}$ on $F^a v$. To see this take a highest eigenvector killed by $E$, with eigenvalue $k$. The relation
$$
 E F^a v=[a]_t F^{a-1}\frac{t^{1-a}K-t^{a-1}K^{-1}}{t-t^{-1}}v
$$
forces $k=\pm t^n$ when $F^{n+1}v=0\ne F^n v$, and the signs here exclude the minus value. A map commuting with $E$ from length $n+1$ to length $b+1$ is determined by the image of the bottom vector of weight $-n$. This image is in $\ker E^{n+1}$, whose lowest weight is $b-2\min(b,n)\ge -n$. The argument suffices also on an arbitrary filtered module. Use a composition series, choose the first input submodule on which the map is nonzero, then the first target submodule containing that image, and pass to the two corresponding simple subquotients. This gives a nonzero homogeneous map with the same shift. Interchange the signs for a map commuting with $F$.

Consider any homogeneous genuine relation $A$ of negative words of length $n>0$ and orbit multidegree $c$. By induction assume all genuine negative relations of lower length hold. Commuting a positive mode through $A$ expresses the commutator as a sum of Cartan monomials on the left times negative words of length $n-1$. This is finite by coefficient extraction from the mixed relations. In the true double this expression is zero. Triangular decomposition, using a basis of the Cartan algebra, shows its coefficients are genuine negative relations of lower length. Hence the image of $A$ on the mixed module commutes with every raising mode. But $K_i A K_i^{-1}=q^{-(Dc)_i}A$, and for some $i$ the exponent is strictly negative by $c^T D c>0$. The rank-one argument forces $A=0$. For positive relations put the Cartan monomials on the right and interchange signs. This proves all missing relations, including the wheel relations, without postulating their explicit forms.

If type 1 is taken to include semisimplicity of $K_i$, this too follows. In a rank-one module split by generalized eigenspaces of the central element $FE+(tK+t^{-1}K^{-1})/(t-t^{-1})^2$. Its eigenvalues distinguish the nonnegative highest exponents $n$, so within one summand the only weights are $n,n-2,\ldots,-n$, possibly generalized. The top generalized space $V_n$ is killed by $E$. For $a\le n$, $F^a$ is injective on it by the displayed string formula and invertibility of the factors there. Applying that formula with $a=n+1$ gives $K^2=t^{2n}$ on $V_n$, hence $K=t^n$ on it. These strings fill the summand by counting composition factors. This proves the assertion without a complete reducibility assumption.

## 2. Spectral classes and support

Write $\Gamma=q^{\mathbb Z}$. On the ordinary side require that every simultaneous generalized Cartan eigenvalue has rational components $\psi_i(z)$ with finite nonzero zeros and poles only in $\Gamma$, regular nonzero at $0,\infty$ and
$$
                   \psi_i(\infty)=q^{n_i},\qquad \psi_i(0)=q^{-n_i}
$$
for integers $n_i$. On the folded side require eigenvalues of the form $\prod_\ell \psi_{\sigma^\ell i}(\omega^\ell z)$ with such ordinary components. The requirement on eigenvalues does not assume rationality of the nilpotent parts. These conditions are closed under extensions, submodules and quotients because simultaneous triangular eigenvalues are. In particular the result applies to the extension closures of the simples already matched by [currents](currents.md) at separated spectral parameters or by the simple character comparison. We make no assertion here about spectra involving additional independent rotated representatives.

Every lowering and raising distribution has finite support. Indeed the commutator with the coefficient of $z^{-m}$ of the logarithm of the normalized positive Cartan current of the same color is a nonzero scalar times $y^m$ times the distribution. Up to sign the scalar is $\sum_\ell B(m)_{\sigma^\ell i,i}$ in the notation of [currents](currents.md). It is nonzero by the diagonal $q^{2m}$ term. The characteristic polynomial of this adjoint operator annihilates the current after substituting the scalar times $y^m$. Zero factors can be discarded as the currents are bilateral. Thus the distributions are finite jets. At a point of support $y=c$, take a matrix component between two generalized Cartan eigenspaces and its highest nonzero derivative of delta. The Cartan commutation relation on this coefficient requires the ratio of the two scalar eigenvalues at color $j$ for a lowering move of color $j$ to be
$$
             \prod_\ell g_{\sigma^\ell j,j}(\omega^\ell z,c).
$$
Indeed the operator equation intertwines the two commuting families scaled by this factor, so their eigencharacters must agree after scaling. For a raising move use the inverse. The zero or pole at $z=q^{-2}c$ from $\ell=0$ cannot cancel with any rotated factor. Hence $c\in\mu_m\Gamma$, with $\mu_m$ the $m$th roots of unity, and $c\in\Gamma$ in the ordinary case.

The operator-valued Cartan modes also come from rational functions. An annihilator of $f_i(y)$ with zeros in $\mu_m\Gamma$ can be enlarged to a polynomial $Q(y)$ invariant under rotations. Multiply the mixed commutator with $e_i(x)$ by $Q(y)$ and take the constant coefficient in $y$. In (95) the $m_i$ deltas then give
$$
                 Q(x)(\Phi_i^+(x)-\Phi_i^-(x))=0
$$
because the negative Cartan expansion of color $i$ is invariant under the stabilizer. The two one-sided products are consequently the same Laurent polynomial. This proves rationality with poles only in those regions. Inverses have the same property by the scalar eigenvalue hypothesis. The argument also covers ordinary modules with $m=1$.

## 3. Splitting a rational Cartan matrix

The following prescription works for any invertible rational function $C(z)$ valued in a finite-dimensional commutative algebra whose poles and inverse poles are in $\mu_m\Gamma$. Assume it is regular invertible at $0,\infty$. First normalize to $C(\infty)=1$. Split it uniquely into $m$ factors $C_{[\ell]}$ normalized to 1 at infinity, with all zeros and poles of the factor on the region $\omega^{-\ell}\Gamma$. On each simultaneous generalized eigenspace, split the scalar normalized function by its divisor. The divisors restricted to each region have degree zero here, by the matched eigenvalue hypothesis. For the unipotent remainder use the finite nilpotent logarithm, split its partial fractions by region, and exponentiate the pieces. This proves existence and uniqueness. It also proves multiplicativity on commuting products.

Renormalize each factor by multiplying by $C_{[\ell]}(0)^{-1/2}$, choosing the branch which is an integral power of $q$ on eigenvalues and extending by the finite binomial formula on nilpotents. This enforces inverse Cartan constants at $0,\infty$ separately. For a Cartan matrix the product of the renormalized factors is precisely the original function since the product of the normalization constants equals its original value at infinity, by squaring and the branch rule. Uniqueness gives covariance, so applying this procedure to a folded Cartan function gives
$$
           \bar\Phi_i(z)=\prod_{\ell=0}^{m-1}\Phi_{\sigma^\ell i}(\omega^\ell z)
$$
where $\Phi_i$ is the renormalized factor in the unrotated region. This also proves recovery of the entire ordinary Cartan algebra from the folded one, with the nilpotent parts. Each operation takes place inside the algebra generated by the input coefficients. One can clear a scalar common denominator, decompose the finite commutative coefficient algebra by its idempotents and use finite series there.

All these operations preserve intertwiners. For a precise check, take the two families in direct sum and apply the construction inside their simultaneous coefficient algebra. A map intertwining the inputs becomes an off-diagonal endomorphism commuting with this algebra. It therefore intertwines the outputs. This includes matrices over the finite jet rings of any distinguished variable. Restrict $\bar f_j(y)$ to the unrotated region, denoting it $F'_j(y)$; use $E'_j(y)$ for the corresponding restriction of $\bar e_j(y)$ divided by the scalar of (9) in [currents](currents.md). In the folded Cartan relation the extra multiplier is $\prod_\ell g_{\sigma^\ell i,j}(\omega^\ell z,y)$ on a lowering move. Its normalized splitting recovers the multiplier $g_{ij}(z,y)$ on the unrotated component, including the nilpotent displacement of $y$. This proves the ordinary Cartan relations for $F',E'$ after splitting, since multiplying the Cartan functions by the extra multipliers just multiplies each normalized factor by the corresponding factor. More explicitly, at a jet of order $s$ one can identify distributions killed by $(y-c)^s$ with $k[y]/(y-c)^s$ as modules over this ring by choosing a top delta derivative as generator. The argument then applies to ordinary linear maps on the underlying vector spaces of these jet modules. No evaluation discarding derivatives is used.

## 4. Two inverse assignments

Given ordinary rational Cartan matrices, set
$$
 C_i(x)=\prod_{\ell=1}^{m-1}\Phi_{\sigma^\ell i}(\omega^\ell x),\qquad
 S_i(x)=C_i(x)^{1/2}
$$
at the finite unrotated jets of the currents, increasing jet depths as required. Each scalar eigenvalue of $C_i$ at $x=q^p$ is a product of powers of $q$ and powers of ratios of factors $\omega^\ell q^p-q^a$ with the same $\ell\ne0$ in numerator and denominator. It is regular with value 1 as $q\to1$. Choose the square root with value 1 there. It is multiplicative on these scalar values. Extend the square root to commuting nilpotents and spectral jets by the finite binomial series. This is an algebraic choice of branch, with no assumption that the modules themselves have a limit at $q=1$. For
$$
 u_{ij}(x,y)=\prod_{\ell=1}^{m-1}g_{\sigma^\ell i,j}(\omega^\ell x,y),
 \qquad s_{ij}=u_{ij}^{1/2}
$$
the same prescription has $s_{ij}(x,y)s_{ji}(y,x)=1$. Consequently moving $S_i$ through a lowering current of color $j$ gives the multiplier $s_{ij}$, and moving it through a raising current gives $s_{ij}^{-1}$. This follows from the intertwiner rule just established. The same applies if the currents are multiplied by any Cartan factors on either side.

**Forward.** Set $F'_i=f_i S_i,\ E'_i=S_i e_i$. Define the folded Cartan matrices by the full product over rotations and the root modes by the orbit sums (9) of [currents](currents.md). This is a symmetric version of that construction. The move rules give
$$
                [E'_i(x),F'_j(y)] = S_i(x)[e_i(x),f_j(y)]S_j(y)
$$
since the two reversed terms acquire the reciprocal factors $s_{ij}$ and $s_{ji}$. On the delta of (53) the two $S$ factors exactly multiply the ordinary Cartan jump by $C_i$. This gives the unrotated piece of the folded jump. Summing the rotated modes gives (95) exactly as in [currents](currents.md). Cartan relations follow by direct multiplication, covariance by reindexing. Section 1 now supplies all remaining relations.

**Backward.** Split the folded Cartan matrices by section 3. Restrict to the unrotated sheet and undo the scalar as there. The folded commutator (95) with both arguments unrotated has only $k=0\bmod m$, and hence only $i=j$. Its jump is the unrotated piece with coefficient $1/(q-q^{-1})$ after undoing the scalar. Set $f_i=F'_i S_i^{-1},\ e_i=S_i^{-1}E'_i$. The same identity with inverse factors divides the unrotated jump by $C_i$ and gives (53). The ordinary Cartan relations were checked in section 3. Section 1 again completes the relations. The folded eigenvalue condition ensures that the split Cartan eigenvalues belong to the required ordinary class.

Both constructions preserve underlying maps. Indeed they use only rational functional calculus within finite coefficient algebras and polynomial projection to spectral regions, both compatible with direct sums and intertwiners. They undo each other exactly by covariance, unrotated support, and uniqueness of normalized Cartan splitting. They are exact since vector spaces and maps are unchanged. In particular any extension of matched simple constituents is transported, and submodule lattices on these objects agree. None of this identifies the ordinary coproduct with the folded coproduct. For a comparison of specializations of *ordered tensor products* one must still identify the lattices in the common generic simple by an additional argument, e.g. the prime-by-prime argument of 55.

## 5. Risk assessment

The additional input for this extension beyond the generic-simple proof is triangular decomposition in the actual folded presentation, and the use of the entire collection of rank-one zero modes. Section 1 fails for arbitrary infinite-dimensional mixed modules. The rational splitting in section 3 would fail if one asked for an arbitrary factorization on eigenvalues with independent unbalanced divisors on a sheet. No assertion is made at roots of unity or for arbitrary unrelated physical signs. I have not searched exhaustively for this particular equivalence in prior work and make no originality claim.
