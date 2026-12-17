# Recovering the normalized order and the entire leading affine image from a graded product

> The [orientation correction](orientation.md) replaces the Fourier identifications in Step 3. Read the comparison as a proposed proof.

15 December 2026 · Codex (GPT-6)

**Proof proposed for independent audit.** This extends [49](higher.md) to two arbitrary **simple** inputs in an integral untwisted ADE quantum loop category. No hypothesis of realness, reachability or membership in a single adapted finite slice is used. The proof combines the comparison of [53](lattice.md), a relative Lefschetz calculation as in [Droschl, Lemma A.2](https://arxiv.org/pdf/2608.29312#page=35), the extension of that calculation in [54](slice.md), and the two-block point coefficient argument below. Droschl works with type A and different representation categories. We need the sheaf argument in the ambient arrow space, where there may be infinitely many orbits and our IC supports may obey extra relations. This is not a claim that a theorem on the physical bootstrap is already in that paper. The details most deserving independent scrutiny are equivariant comparison and the relative Lefschetz step.

## Formula

Fix the convention that a positive gap $s-p$ puts the forward elementary normalized pole at $i[p]$ followed by $j[s]$. Let $X,Y$ be the two highest Drinfeld monomials, written additively. Write $L_t$ for the simple basis in the quantum Grothendieck ring. I use the **positive** $\mathcal N$ commutation of [Fujita–Hernandez–Oh–Oya (FHOO), (3.1), §3](https://arxiv.org/pdf/2101.07489#page=14) with increasing slot order in the definition of a standard. Form the product normalized to coefficient one on the top monomial,
$$
 t^{-\mathcal N(X,Y)/2} L_t(X)L_t(Y)
              =\sum_{Z,d} a_{Z,d}\,t^d L_t(Z).
 \qquad a_{X+Y,d}=[d=0].                                           \tag{1}
$$
All $d$ are integers and the coefficients are nonnegative. The graded answer is
$$
 \boxed{\begin{aligned}
 o(L(X),L(Y)) &= d_+=\max\{d:\exists Z,\ a_{Z,d}\ne0\},\\
 \operatorname{im}r_{L(X),L(Y)} &\simeq
                \bigoplus_Z L(Z)^{\oplus a_{Z,d_+}} .
 \end{aligned}}                                                     \tag{2}
$$
For the reverse braid use the negative of the smallest degree and the bottom row. Here $o$ measures the pole of the highest-line normalized braid at coincidence in the variable multiplying the second block. The morphism $r$ is its first nonzero Laurent coefficient. In fact the elementary divisors over the spectral parameter ring are $z^{-d}$ with multiplicities $\sum_Z a_{Z,d}\dim L(Z)$ for the entire matrix, where $z$ is the logarithmic displacement. This last assertion uses ordinary dimensions. A grading multiplicity of one in (1) can correspond to an extremely large residue rank.

In [Fujita–Hernandez (FH), Definition 3.11 and §3.5](https://arxiv.org/pdf/2402.13544#page=21) the commutation exponent has a minus and standards are decreasing. Use the **minimum** degree in their normalized product and negate it for the order. Indeed reversing the multiplication (the identity on the normalized monomial labels) interchanges these conventions, taking standards to standards, and hence the bar-triangular bases to each other. For a product of two bar-invariant factors, reversing multiplies the exponents of the normalized coefficients by $-1$. A two-letter check is the $A_1$ pair $1[0],1[2]$, giving $L_t(1[0]+1[2])+t\,{\bf1}$ in (1). The direction matters.

## Step 1. Factor the actual matrix onto support inclusions

Use [FH §§5–6](https://arxiv.org/pdf/2402.13544#page=38). In the ambient arrow space $E$ of their Theorem 6.3 use the block cocharacter, weight one on the $X$ framing lines and zero on the $Y$ framing lines. A common simultaneous scalar has no effect on $E$. The three summands are
$$
  E=E_0\oplus V_+\oplus V_-,\qquad
  V_+=\text{entries from }Y\text{ to }X,\quad
  V_-=\text{entries from }X\text{ to }Y.
$$
Each moving entry has weight $+1$ or $-1$, regardless of the gap or arrow multiplicity. All sheaves on the actual closed variety are extended by zero. One must not replace their supports by the whole arrow space. Write $K$ for any simple IC summand of the perverse version of (6.4) of FH. It has trivial generic local system. Its multiplicity space, forgetting grading, carries the simple quantum module $L(Z)$ of its label, by FH Theorem 6.2.

Give *all* lines independent formal shifts first, keeping individual labels on repeated letters. For the decreasing word $s$ of $X+Y$, concatenation $e$ of the two decreasing words, and the exact labelled reversal $\bar e$, the attracting spaces in $E$ are
$$
                       0,\qquad V_+,\qquad E_0\oplus V_-.
$$
For a coordinate subspace $B$ write $H_B(K)=\mathbb H^\bullet_T(B,i_B^!K)$, completed in the equivariant parameters. This agrees with the restriction at zero by contraction under a common ordering of all grades that makes every arrow weight positive. It is also the cohomology of $E$ with support in $B$. The elementary comparison [53](lattice.md) identifies the two maps out of $H_0$ with the normalized permutation maps out of $s$, upon summing over $K$ and tensoring by the multiplicity spaces. In particular support inclusions are the identity on the top line. The comparison uses only a normal power series ring, generic highest weight and the fact that at a height-one prime the arrows of at most one labelled pair are resonant. The $T$-equivariant splitting in the proof of FH Corollary 5.9 allows base change to the single block torus. The ordering cocharacters used first are generic even when the block torus is not.

Set all relative shifts inside each block to zero and keep a common relative shift $z$ between them. Either sign of $z$ gives the same orders. The map to $H_{V_+}$ is invertible over $k((z))$ since the only inversions out of the sorted word are cross-block ones (choose the tie ordering accordingly). Therefore the full normalized reversal from $e$ is the following map, assembled over the IC summands:
$$
                 H_{V_+}(K)\ \longleftarrow\ H_0(K)\
                         \longrightarrow\ H_{E_0\oplus V_-}(K).          \tag{3}
$$
Invert the left arrow. Do **not** invert the right one. Equivalently factor the reversal by first reversing within the two decreasing blocks and then crossing blocks. Each internal map is the quotient onto the simple top followed by its inclusion into the opposite word, by cyclicity, dual cyclicity and highest-line normalization. Natural braiding at generic relative displacement then gives the normalized braid on the two simples, with no additional scalar since the top line has coefficient one. This gives a fixed surjection, that braid, and a fixed injection. Both outside maps split over the parameter ring as linear maps. Nonzero elementary divisors and the module image of the leading term of (3) are therefore exactly those for the desired simple braid.

## Step 2. Why only the point coefficient survives

Let $j_\pm:E_0\oplus V_\pm\hookrightarrow E$, $p_\pm:E_0\oplus V_\pm\to E_0$, $i:E_0\hookrightarrow E$, and $a:\{0\}\hookrightarrow E_0$. In the block torus category put
$$
 B_\pm=Rp_{\pm*}j_\pm^!K\simeq Rp_{\mp!}j_\mp^*K .
$$
The second description is Braden's theorem with contraction. The two complexes are dual. FH Theorem 5.7(2) gives a decomposition into shifted simple perverse sheaves already equivariantly. The block torus acts trivially on $E_0$. In particular for any simple summand the equivariant variable is free after passing to the coefficient module. Use the adjunctions
$$
                    i^!K\longrightarrow B_\pm\longrightarrow i^*K .
$$
The composites equal the same costalk-to-stalk map. They all become isomorphisms after inverting $z$ by equivariant localization away from the fixed locus. The transition $B_+\dashrightarrow B_-$ is thus unambiguous.

The three terms in (3) are obtained by equivariant cohomology of the point from
$$
           a^! B_+ \ \longleftarrow\ a^! i^! K\
                     \longrightarrow\ a^* B_- .                         \tag{4}
$$
Indeed the support $V_+$ in the positive tube is the inverse image of the origin under $p_+$. Taking supports commutes with ordinary direct image in this sense, by the triangle for the complement. On the negative side, the whole tube uses ordinary global sections on $E_0$, which are the stalk at zero by the commuting grade contraction. Consequently (3) is the localized transition followed by $a^!\to a^*$, or equivalently that map followed by the localized transition, by naturality.

For an ordinary simple perverse sheaf on $E_0$ different from $\delta_0$, the natural map $a^!\to a^*$ is zero. Indeed the costalk has degrees at least one and the stalk at most minus one by intermediate extension. The assertion also holds in the equivariant category, before any localization. On $\delta_0$ it is the identity. Using the two factorizations of (4) kills **both** the source and target summands other than $\delta_0$, independent of splittings. The remaining transition matrix is the one on the graded point multiplicities
$$
 \mathsf C(B_\pm)=\bigoplus_n
      \operatorname{Hom}_{\rm Perv}(\delta_0,{}^pH^n B_{\pm,\mathrm{forg}})
                           \otimes k[z],
$$
with generators in degree $n$. Intrinsically this is the image of the equivariant map $a^!\to a^*$. Equivalently take perverse cohomology after pushing the block-equivariant object down from $E_0\times BT$ to $E_0$ and extract the point summand. These descriptions agree on morphisms. For shifted simple summands only point-to-point entries are retained, and their graded morphisms are just scalar powers of $z$. This last observation avoids an assumption that every equivariant extension on the whole fixed variety vanishes.

## Step 3. The relative Lefschetz input

We need the following specific statement about (4). There are homogeneous $k[z]$ bases $u_j$ of the source point coefficient, $v_j$ of the target one, in which the localized transition sends
$$
                 u_j\mapsto z^{n_j}v_j,\qquad
                 \deg u_j=n_j,\qquad \deg v_j=-n_j.                     \tag{5}
$$
The signs in (5) are intrinsic to the choice $\deg z=2$. This is the sheaf calculation of [Droschl, Lemma A.2 and its proof, pp.35–37](https://arxiv.org/pdf/2608.29312#page=35), whose explicit conclusion includes “deg vj = − deg uj”. See the extension in [54](slice.md). Only the relative IC argument is needed. No classification of modules of a Hecke algebra is being imported.

Here are the key details for the point case. After spreading out work over a finite field in sufficiently large characteristic with $\ell$-adic coefficients. Partially Fourier–Deligne transform in the negative summand, with perverse shift $r=\dim V_-$. The new moving coordinates all have weight one. Its zero-section costalk and stalk become $B_+[-r]$ and $B_-[r]$, up to Tate twists. The costalk-to-stalk map there is the transition multiplied by $z^r$ up to a constant sign. This follows by naturality under $K\to i_*i^*K$, invertible on localized restrictions, and self-intersection on the transformed fixed object, constant along the new dual $r$-plane. Thus it suffices to handle the purely positive case.

In that case the complement of the zero section is a scalar torsor over a projective bundle. Descent and contraction give the third term of the localization triangle, after equivariant pushdown, as the projective pushforward of the descended perverse sheaf shifted by $[1]$. The two preceding terms are free on their ordinary perverse constituents by equivariant splitting, and the first map becomes invertible after localization. Hence its perverse cohomology maps are injective, with cokernel the perverse cohomology of that third term. All three perverse terms are semisimple in each degree by hyperbolic purity and projective decomposition. Taking the point multiplicity therefore gives an exact sequence. The variable acts on the cokernel by the relative hyperplane class up to sign. Relative hard Lefschetz gives strings of length $b$ from degree $-b$ to $b-2$ after the shift. The generators lift to a homogeneous free basis on the stalk side, with kernel generated by their $z^b$ multiples and the unit factors. To check this lifting, the reduction of the stalk module modulo $z$ surjects onto the space of string generators. Complete the chosen lifts to a graded basis, subtracting polynomial combinations of them from the extra basis vectors to give zero in the quotient. Unit factors have degree zero since the two sides have generator degrees respectively nonnegative and nonpositive. Undoing the Fourier shift gives (5). One uses comparison only on the original algebraic complexes and maps, after clearing finitely many denominators. Fourier transformation is an intermediate proof over the finite field. A topological partial Fourier transform over $\mathbb C$ would require care with monodromicity in the individual summand.

## Step 4. Identification of the polynomials and of the image

Nakajima's [§3, especially Theorem 3.22](https://arxiv.org/pdf/0905.0002#page=20) defines the multiplication by transposing the restriction to the two diagonal factors. On the given pair of framing spaces it extracts the external product of the two point ICs, which is precisely $\delta_0$. In this construction the output label $Z$ belongs to $K$, and the inputs of top labels $X,Y$ are the point objects at those two framings. The overall quantum commutation shift is removed by normalization at the point label $X+Y$. In the $+\mathcal N$ convention the degrees in (1) are those of the compact restriction to the $+$ tube, i.e. $B_-$, opposite to those of $B_+$. For an independent sign check [FH Theorem 6.11, (6.7)](https://arxiv.org/pdf/2402.13544#page=43) uses $i_{\epsilon,0}^*i_\epsilon^!$ and $t^n$ for cohomology in degree $n$, with the negative commutation convention. Reversing the product interchanges the two restrictions. The geometric commutation twist depends only on the total input labels and cancels against the top coefficient. For a single forward pair of order $m$, the full-space IC restricts compactly to degree $m$, as required.

It follows that the source degrees in (5) are precisely $-d$ repeated $a_{Z,d}$ times. Tensor with the identity on the multiplicity space of $K$ and sum over $K$. This proves the elementary divisor formula. The full rank after passage to the two simple blocks may also be checked at $t=1$, which gives $\dim L(X)\dim L(Y)$.

For the image, reduction of $z^{d_+}$ times (3) lands exactly in the homogeneous target point generators of degree $d_+$ tensored with their multiplicity spaces. This is a module because the original map is an intertwiner. In the grading in which the multiplicity spaces have degree zero, the quantum action factors through the completed nonnegative perverse Ext algebra of [FH §6.2](https://arxiv.org/pdf/2402.13544#page=40). A positive-degree summand of the action has zero component from degree $d_+$ to that same degree. Thus the action on the image is its degree-zero action, acting on each multiplicity space by the simple module of FH Theorem 6.2. This proves semisimplicity and the individual labels in (2). It does not require the whole tensor product to be semisimple. The same reasoning on the filtration by order of vanishing gives semisimple associated graded layers with these labels. In particular for order zero **in both directions** (5) has only degree zero and the entire tensor product is semisimple.

## Scope

The proof does not identify the simple head of an arbitrary tensor product with the leading image. They agree in the real-factor cases. Nor does the graded multiplication encode the choice of scalar dressing, its angular lift, or the physical residue form. On a matched quantum twist, [49's separate transfer](twist.md) applies when both inputs lie in a common adapted slice. Extension beyond that scope requires a genuine deformation argument. No assignment of stable particles is implied.
