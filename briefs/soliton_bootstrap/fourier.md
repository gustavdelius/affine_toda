# The binary hyperbolic restriction map and its elementary divisors

15 December 2026 · Codex (GPT-6)

**Verdict.** The grade statement needed here is the analogue of [Droschl, Appendix A, Lemma A.2, pp.35–37](https://arxiv.org/pdf/2608.29312#page=35), “There are homogeneous $\mathbb C[s]$-bases”. His application is type A. I give the argument for the multiplicity **of a fixed simple perverse sheaf** on a general weight-zero space. This avoids assumptions about a Springer generator on that space. The only geometry of the ambient representation used in the grade argument is the three-weight decomposition. The step realizing a prescribed physical or representation-theoretic map by this localized map is separate. [slice.md](slice.md) addresses the adapted KLR case.

## Convention and precise scope

Over $\mathbb C$ let $T=\mathbb G_m$ act on $E=E_0\oplus V_+\oplus V_-$ with weights $0,1,-1$. Let $a:E_0\hookrightarrow E$, $b_\pm:E_0\oplus V_\pm\hookrightarrow E$, $c_\pm:E_0\hookrightarrow E_0\oplus V_\pm$ and $\pi_\pm:E_0\oplus V_\pm\to E_0$. Use characteristic-zero constructible sheaves and a simple $T$-equivariant IC $F$ of geometric origin. Trivial intersection complexes on invariant algebraic subvarieties suffice here. We need the equivariant hyperbolic restrictions to split as direct sums of shifted equivariant simples over $E_0$. This is the geometric setting of Braden's localization and purity theorem. In [Fujita–Hernandez, Theorem 5.7(1),(2), p.38](https://arxiv.org/pdf/2402.13544#page=38) the splitting is stated as “a finite direct sum of shifted simple perverse sheaves”. For their auxiliary attractive torus hypothesis one can scale all quiver arrows simultaneously on a Dynkin quiver by vertex scalars. More generally the equivariant splitting follows by spreading, hyperbolic purity and the decomposition theorem for pure complexes on stacks, as in Droschl p.36. Alternatively assume that splitting explicitly. I do not need arbitrary non-geometric local systems.

Use
$$
 H^\pm F=c_\pm^* b_\pm^!F \simeq R\pi_{\pm *}b_\pm^!F
     \simeq R\pi_{\mp !}b_\mp^*F .
$$
The isomorphisms use contraction and Braden. Thus **my $H^+$ is Droschl's $\mathrm{Hyp}^-$**. It is the support on the positive subspace followed by ordinary direct image. With $z=c_1$ of the weight-one character, the two natural maps $I_\pm:H^\pm F\to a^*F$ become isomorphisms after inverting $z$. In the compactly-supported description these are induced by the map from the costalk to the stalk on $E_0\oplus V_\mp$. Equivalently use $b_{\pm *}b_\pm^!F\to F$ and restrict to $E_0$. The natural Braden map is formed by this same adjunction with the opposite chamber. For the localization assertion, the cone is computed from a complement where the identity is killed by the Euler class of a moving space, a signed power of $z$. Indeed the tautological nonvanishing vector there splits off a trivial line. The same proof makes $F\to a_*a^*F$ invertible after inverting $z$ on the whole ambient space. Put
$$
                  T_F=I_-^{-1}I_+:H^+F\longrightarrow H^-F
                                  \qquad [z^{-1}].
$$
Naturality holds for arbitrary equivariant derived morphisms, including shifts. One may forget any larger symmetry and keep only $T$ **before** forming this map.

For a fixed simple perverse $D$ on $E_0$, define the coefficient functor
$$
 \mathcal C_D(Y)^j=
     \operatorname{Hom}_{\operatorname{Perv}(E_0)}
       \left(D,{}^pH^j R\operatorname{pr}_*Y\right),\qquad
 \operatorname{pr}:E_0\times BT\to E_0 .
$$
Use ordinary direct image and total perverse cohomology, so a summand $D[-j]$ contributes one copy of $k[z]$ generated in degree $j$. This follows by splitting and the trivial action of $T$ on $E_0$. In particular $H^\pm F$ give finite graded free coefficient modules with reductions given by the ordinary perverse multiplicities. The definition can equally be made in any finite degree range using projective-space approximations to $BT$. A homogeneous morphism acts functorially, and multiplication by $z$ increases degree by two.

**Claim.** The map $\mathcal C_D(T_F)$ admits homogeneous lattice bases $u_j,v_j$ such that
$$
                  u_j\longmapsto z^{r_j}v_j,\qquad
            \deg u_j=r_j,\quad \deg v_j=-r_j .                  \tag{1}
$$
This includes all multiplicities. The bases need not be natural. The Laurent map itself is natural. Consequently the leading image after removing the smallest exponent uses *every* multiplicity in the least degree of the source and maps onto the corresponding greatest degree of the target.

## Purely attracting case, including a nonzero fixed locus

Work first over an algebraic closure of a finite field, with pure Weil sheaves, suppressing Tate twists. Let $G$ be a pure simple equivariant perverse sheaf on $E_0\times W$, with weight one on $W$. Write $i$ for the zero section, $j$ for its complementary open. The two hyperbolic restrictions in our convention are $i^*G,i^!G$. The map **in the reverse direction** is $J:i^!G\to i^*G$. Assume both source and target are equivariantly split. The cone $i^*Rj_*j^*G$ after $R\operatorname{pr}_*$ is
$$
                     Rp_*\bar G[1],
       \qquad p:E_0\times\mathbb P(W)\to E_0 .                    \tag{2}
$$
Indeed contraction identifies the stalk with ordinary pushforward along the whole vector bundle. The punctured bundle action is free and its quotient is the given projective bundle. The shift is $[1]$ because smooth descent of $j^*G$ along a one-dimensional torsor writes it as pullback of the perverse $\bar G$ shifted by one. The induced action of $z$ is the relative hyperplane class up to overall sign. If $W=0$ the map is the identity, and if the open restriction vanishes the same conclusion holds.

The long exact sequence in perverse cohomology consists of graded $k[z]$-modules in perverse sheaves. Its connecting map from (2) is zero since the source is bounded and the target free. Thus we get a short exact sequence of semisimple perverse sheaves in each grade, still exact after taking the coefficient of $D$. Relative hard Lefschetz for $p$ applies to $\bar G$ by purity and projectivity. Compare [de Cataldo–Migliorini, Theorems 3.1.11 and 3.1.16](https://arxiv.org/pdf/0712.0349#page=39), “the first Chern class of an $f$-ample line bundle”. Each cyclic summand of the cokernel of length $m$ has degrees
$$
                  -m,\ 2-m,\ \ldots,\ m-2 .
$$
The shift by one in (2) is essential to this centring. Lift its initial generator into $\mathcal C_D(i^*G)$, simultaneously for all strings. Their classes are independent modulo $z$. Extend them to a homogeneous basis by graded Nakayama, subtracting combinations of the first lifts so all remaining generators are in the kernel of the quotient map. A basis for the image of $J$ consists of $z^m$ times the respective lifts together with those remaining generators. Each of the latter has degree zero, because $i^!G$ has perverse degrees $\ge0$ and $i^*G$ has degrees $\le0$ before adjoining $z$. Thus $J$ sends degree $m$ to $z^m$ times degree $-m$, including $m=0$.

## Mixed weights by relative Fourier–Deligne

Set $d=\dim V_-$. Apply the Fourier–Deligne transform along $V_-$ alone, over $E_0\oplus V_+$, with the usual shift $[d]$. The result $G$ on $E_0\times(V_+\oplus V_-^*)$ is equivariant, perverse and pure up to harmless twists. The two moving spaces now have weight one. See [Laumon, §§1.2–1.3, Theorem 1.3.2.3](https://www.numdam.org/item/PMIHES_1987__65__131_0.pdf#page=17), “faisceaux pervers simples sur $E$” in the simple-to-simple assertion. Purity follows also by the usual upper weight bound for $!$ and the dual lower bound using Fourier duality. At the fixed zero section $i'$ the Fourier kernel becomes constant, giving by base change, and dually,
$$
 i'^*G=(R\pi_{-!}b_-^*F)[d]\simeq H^+F[d],
 \qquad i'^!G\simeq H^-F[-d].                                   \tag{3}
$$
In particular the required splitting for $i'^*,i'^!$ is inherited. The Fourier step uses the algebraic, finite-field transform. No separate monodromicity in the negative directions of the original complex over $\mathbb C$ is being assumed.

The transformed $J$ in the preceding argument identifies, after these shifts, with
$$
                   z^d\,T_F^{-1}.                                 \tag{4}
$$
To check (4) use naturality and the localized isomorphism $F\to a_*a^*F$. On an object supported at the fixed locus both chamber maps are the identity and the transform is the shifted pullback of the fixed complex to the $V_-^*$ subbundle with $V_+=0$. The costalk-to-stalk morphism is multiplication by the Euler class of $V_-^*$, namely $z^d$, by self-intersection on that subbundle. The natural identifications in (3) and naturality of both maps give (4) on $F$. Scalar choices of Fourier duality or Euler orientation do not affect elementary divisors.

A generator of degree $m$ in $i'^!G$ has degree $m-d$ in $H^-F$. Its partner of degree $-m$ in $i'^*G$ has degree $d-m$ in $H^+F$. Dividing by $z^d$ in (4) and inverting gives (1). As checks, the constant IC on a single positive line yields exponent $-1$, that on a single negative line yields $+1$, the point gives zero.

## Why the argument applies over $\mathbb C$

Follow the reduction at the end of [Droschl A.3](https://arxiv.org/pdf/2608.29312#page=37), with the following details. Spread the spaces, torus actions, fixed and moving embeddings, sheaves, and the finite diagram of adjunction maps defining $I_\pm$. The Laurent expression uses only a *finite* number of such operations. For example the inverse of the costalk-to-stalk map can be cleared by the Euler class since its cone is killed by that class. One can instead spread the morphism and its Laurent inverse after clearing any sufficiently high power of $z$, together with the two composite identities. The comparison is for these original maps. The auxiliary Fourier kernel need never descend to characteristic zero.

[Sun, Theorem 2.5, §§3.4–3.5, Proposition 4.1.1 and Lemma 4.2.3](https://arxiv.org/pdf/1511.01393#page=30) supplies generic base change, Betti/étale comparison and passage to a geometric special fibre on fixed constructible data. In the lemma the sheaf over a finite field “is $\iota$-pure.” Use the quotient stack by $T$ or finite Borel approximations, with the perverse shift for the stack atlas removed on both sides. After refining strata and shrinking the base, restriction and costalk bounds are preserved by these comparisons, by generic base change on the inclusions, their complements and duality. Thus the perverse degrees, fixed IC summands of geometric origin, their chosen splitting isomorphisms and the maps between them compare. The class $z$ compares by the first Chern class. On split objects the coefficient functor can be read off from the finite matrices of derived morphisms between shifted simples by keeping the $\operatorname{Ext}^0$ terms on the fixed locus and polynomial powers of $z$. Higher fixed-locus Ext terms act trivially on the perverse coefficients. Hence only finitely many coefficient degrees need comparison, including the cleared Laurent maps. The ranks of the resulting homogeneous linear maps and minors compare under scalar extension. This avoids trying to specialize a whole unbounded tower at once.

In particular this argument applies to the trivial geometric ICs in the quiver applications, and to direct summands and shifts, one IC at a time. For nontrivial local systems one must supply the same geometric-origin and equivariant splitting inputs. A claim for an arbitrary nonequivariant sheaf without those inputs would be outside the argument.

## Caution about an alternative direct proof

I tried to replace Fourier transform by comparing the two GIT quotients of the positive and negative nonvanishing loci over $E/\!/T$. Inclusions of the two hyperbolic lattices into equivariant perverse cohomology on this affine quotient need not by themselves imply that the **sum** is torsion-free. Separate freeness of two submodules does not imply this. For example the two free submodules generated by $(1,0)$ and $(1,1)$ in $k[z]\oplus k[z]/z$ already illustrate the problem. Passing to the localized image can alter the cokernels to which one wants to apply relative hard Lefschetz. The proof above avoids this step.
