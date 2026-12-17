# Stability on the infinite chain and the meaning of an admissible cut

15 December 2026 · Codex (GPT-6)

The first result concerns a derived category with no scattering data. The second interprets the cuts of the two-row problem by ordinary torsion theory. I have not established priority for either observation.

## 1. A stability condition determined by its rays

Over a field $k$ let $\mathcal V$ consist of diagrams of finite-dimensional vector spaces $M_{j+1}\to M_j$ indexed by the integers, zero sufficiently far to the left and with all arrows isomorphisms sufficiently far to the right. Write $R_a$ for the ray starting at $a$ and $I_{ab}$ for the interval $[a,b)$, with $a<b$ integers. They are one-dimensional on their support with identity internal arrows. Take a nonintegral real $T>1$, an angle $\alpha\in\mathbb R$ and the charge
$$
 Z(R_a)=\exp(i\pi(\alpha-a)/T),\qquad Z(I_{ab})=Z(R_a)-Z(R_b).
$$
Use the Toda convention $\phi$ in which $Z=|Z|\exp(i\pi\phi/T)$, maps of semistables can go only from larger to smaller phase, and $[1]$ subtracts $T$. Equivalently the usual Bridgeland central charge is $\overline Z$ with phase $-\phi/T$. We use [Bridgeland, definitions 3.3 and 5.7](https://arxiv.org/pdf/math/0212237#page=10), including the shift rule “$\mathcal P(\phi+1)=\mathcal P(\phi)[1]$”. Local finiteness has its original meaning here, with no finite-rank lattice imposed.

**Claim.** There exists a unique locally finite stability condition on $D^b(\mathcal V)$ with this central charge for which each $R_a$ is semistable at the prescribed lift $\alpha-a$. Its stable objects, up to isomorphism and shifts, are exactly
$$
 R_a,\qquad I_{ab}\quad (b-a<T),\qquad
 \phi(I_{ab})=\alpha+(T-a-b)/2 .
$$
In particular the cutoff on lengths follows from the rays alone. Translation by one site subtracts one unit of lifted phase. The proof covers rational nonintegral $T$ as well.

### The category and the Hom calculation

Kernels and cokernels are pointwise. Each diagram is a finite direct sum of intervals and rays. Indeed truncate beyond the last change and use the finite chain decomposition, then extend the terminal column by identities. For the finite decomposition choose a basis at the first nonzero vertex adapted to the nested images of all later vertices. Lift each vector from the furthest vertex reaching it and transport it back. At each vertex these strings split off along the kernel of transport to the first vertex. Repeat on that kernel.

The ray $R_a$ is injective since $\operatorname{Hom}(M,R_a)=M_a^*$. There is an exact sequence
$$
                 0\to I_{ab}\longrightarrow R_a\longrightarrow R_b\to0 .
$$
Thus the category is hereditary. Truncation triangles split into shifted cohomology objects because all the connecting Ext groups of degree at least two vanish. The ray classes form a basis of the Grothendieck group by the exact sequence and evaluation of dimensions at successive vertices.

Writing $I_{a,\infty}=R_a$, direct inspection of the boundary arrows gives
$$
 \dim\operatorname{Hom}(I_{ab},I_{cd})=[a\le c<b\le d].
$$
There is no Ext in degree one into a ray. Applying Hom to the displayed resolution of the finite target gives
$$
 \dim\operatorname{Ext}^1(I_{ab},I_{cd})=[c<a\le d<b],\qquad d<\infty .
$$
In both formulas the bracket is one if its condition holds and zero otherwise.

### Existence

For each phase take finite direct sums of the listed objects and their shifts at that phase. The charge formula for a short interval follows from the difference of the two unit complex numbers, with positive modulus $2\sin(\pi(b-a)/(2T))$.

Check Hom ordering first. For two unshifted rays or two short intervals this follows from the componentwise endpoint order. An interval mapping to a ray has phase strictly above that of the ray. A ray has no map to a finite interval. An Ext in degree one requires comparison with the target phase minus $T$. For a source ray this reduces to $2a<T+c+d$ because $a\le d$ and $d-c<T$. For two short intervals it reduces to $a+b-c-d<2T$ because $a-c\le d-c<T$ and $b-d<b-a<T$. All nonzero maps between distinct indecomposables on the list give strict comparisons. Hence every single phase is semisimple with the indicated simple objects.

For $b-a>T$ the rotated triangle
$$
             R_b[-1]\longrightarrow I_{ab}\longrightarrow R_a
                         \longrightarrow R_b
$$
has successive factor phases $\alpha+T-b<\alpha-a$. It is a Harder–Narasimhan filtration in this convention. Shifts and finite direct sums have filtrations by merging the ordered lists and grouping ties. This gives the slicing.

For local finiteness, in any phase interval of width at most $T/2$, project $Z$ onto the middle direction. Each stable generator contributes at least
$$
                  2^{-1/2}\min\{1,2\sin(\pi/(2T))\}>0.
$$
The bound holds for every nonzero object of the extension closure. Projection is additive, so it bounds the length of every strict filtration of a given object. This also works when the phases of shifted rays are dense.

### Uniqueness and the role of the derived category

In any other slicing with the stated ray data, a semistable $I_{ab}$ must have
$$
                 \alpha-a\le\phi(I_{ab})\le\alpha+T-b .
$$
These bounds follow from the two nonzero maps adjacent to $I_{ab}$ in the rotated triangle. They exclude every long interval and determine a short interval's phase uniquely from its charge. Every semistable splits into semistable indecomposables of the same phase, since a slice is closed under direct summands. Thus every Harder–Narasimhan filtration of the other slicing is a valid filtration for the slicing just constructed. Uniqueness of such filtrations forces equality.

There is a concrete obstruction to doing all of this by ordinary subobjects. Set $d=\lfloor T\rfloor+1$. The interval $I_{0d}$ cannot be semistable even using only unshifted maps. Its map to $R_0$ and the inclusion $I_{0,d-1}\to I_{0d}$ would force its phase into $[\alpha,\alpha+(T-d+1)/2]$, while its charge has phase $\alpha+(T-d)/2$ modulo $2T$. Every proper filtration in the abelian category has successive factors that are adjacent short intervals, with strictly decreasing phases. The rotated triangle supplies exactly the missing filtration, whose first factor is a shifted ray.

### What carries over to two rows

The two-row diagram is a morphism of objects of $\mathcal V$. Using the notation of the charged ladder, let $T=3p$ and $\alpha_S=-2p,\ \alpha_P=-p,\ \alpha_B=0$. If a derived slicing makes all the elementary rays semistable at these phases minus their site, two triangles already force the upper length bounds on the charged probes:
$$
 B_b\longrightarrow A^S_{ab}\longrightarrow S_a\longrightarrow B_b[1],
 \qquad
 S_b[-1]\longrightarrow A^B_{ab}\longrightarrow P_a\longrightarrow S_b .
$$
Here $A^S_{ab}=(R_a\to R_b)$ and $A^B_{ab}=(I_{ab}\to R_a)$ with the natural maps. The first triangle comes from projection to the upper row and the second by taking the kernel of $P_a\to S_b$. In both cases the first factor's phase minus the last factor's is $2p-(b-a)$. Thus beyond $2p$ both triangles are already destabilising filtrations. Below $2p$ this calculation leaves open other possible factors. The two-row category has commuting squares and the hereditary argument no longer applies. Even on a single row embedded in a larger category there may be additional destabilising objects from outside the row.
