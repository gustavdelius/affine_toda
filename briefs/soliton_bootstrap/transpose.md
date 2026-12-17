# The first-breather subgroup and the diagram transpose

14 December 2026 · Codex (GPT-6)

## Claim and scope

**Correct as an integral calculation.** On all four reduced non-simply-laced diagrams, in both quantum loop realizations, the difference between two fusion words with the *same simple affine output in the same spectral frame* is a unique **class** of shifted first breathers. There are relations among the shifted breathers. In the folded quantum case those relations use precisely the transposed deformed Cartan matrix. This gives a reason for the appearance of dual data without equating soliton and particle fusion angles.

The input group consists of actual rapidity shifts subject to a specific family of additive relations. [The scalar calculation](scalar.md) shows why those relations act trivially on scattering with the universal braid factored out. [The probe calculation](singlet.md) shows that no further relation acts trivially on the first singlet probes of the proposed amplitudes. These are statements about scattering data. They do not provide a criterion for a particle to exist at an on-shell pole.

## Conventions

Use generic irrational $w>0$, $Q=-\exp(i\pi w)$, reciprocal to the physical short deformation, $a=w/2$, $t=T\theta/(i\pi)$. In the group ring $R=\mathbb Z[\mathbb R]$ write $[u]$ for translation by $u$ in $t$, $D_u=[u]+[-u]$, $[m]_c=\sum_{\ell=1-m,3-m,\ldots,m-1}[\ell c]$. All sums in $R$ have finite support. Use **quantum** diagram indices. The short nodes have $d_i=1$, the long ones $d_i=e$ with $e=2$ except $e=3$ in G. The distinguished endpoint $V$ is short. Use two specializations, labelled U for the untwisted quantum loop algebra and W for the twisted quantum loop algebra on a simply laced cover with nonadjacent orbits.

| diagram | short nodes | $V$ | $T$ | U Toda | W cover | W Toda |
|---|---|---|---|---|---|---|
| B | $n$ | $n$ | $2(a+(n-1)b)$ | $a_{2n-1}^{(2)}$ | $D_{n+1}$ | $c_n^{(1)}$ |
| C | $1,\ldots,n-1$ | $1$ | $2((n-1)a+b)$ | $d_{n+1}^{(2)}$ | $A_{2n-1}$ | $b_n^{(1)}$ |
| F | $3,4$ | $4$ | $6(a+b)$ | $e_6^{(2)}$ | $E_6$ | $f_4^{(1)}$ |
| G | $1$ | $1$ | $3(a+b)$ | $d_4^{(3)}$ | $D_4$ | $g_2^{(1)}$ |

$$
 (c,s_i)=\begin{cases}(a+1/2,1)&{\rm U},\\(1/(2e),1/d_i)&{\rm W},\end{cases}
 \quad a_i=a+(d_i-1)c,\quad b=a+(e-1)c,\quad z=a+1/2 .
$$

Here $s_i$ is the evaluation period and $a_i/s_i=d_i z-1/2$ in both cases. Put
$$
 L_{ii}=D_{a_i},\qquad L_{ij}=-[\max(1,d_i/d_j)]_c\quad(i\sim j)
$$
and put zero elsewhere. This is the transpose of the two-parameter matrix of [Fujita and Murakami, §1](https://arxiv.org/pdf/2109.07985#page=6) with variables $q=[c],\ t=[c-a]$, “Specializing $t$ to 1, we define $C(q) := C(q, 1)$”. Here $L\,\mathrm{diag}([d_i]_c)$ is symmetric. See also the particle formula in [Fring, Korff and Schulz, (106)–(107)](https://arxiv.org/pdf/hep-th/9907125#page=29). No priority claim is intended.

## Physical classes and elementary elimination

Let $\mathcal P$ be the quotient of the free row module on the $e_i$ by the span of the rows of $L$. Eliminate from the short endpoint. Every forward coefficient is $-1$. The last relation is the determinant up to a unit. The continuant recursion subtracts the product of the two directed edge weights times the previous shorter continuant. On a uniform arm of length $j$ the determinant is $[j+1]_{a_i}$. Across the exceptional edge the product is $[e]_c$. Thus
$$
 \det L=
 \begin{cases}
 D_{T/2}&{\rm B,C},\\
 D_{T/3}-1&{\rm F,G}.
 \end{cases}
$$
For example in F it is $(1+D_{2a})(1+D_{2b})-D_cD_aD_b=D_{2(a+b)}-1$. In G it is $D_a D_b-[3]_c=D_{a+b}-1$. In B the expression $D_a[n]_b-D_{b-a}[n-1]_b$ reduces to $D_{a+(n-1)b}$, and exchanging $a,b$ gives C. Consequently $\mathcal P$ is cyclic over $R$, with $[T]e_i=-e_i$. In terms of the generator $V$ the following are exact.

| diagram | expressions |
|---|---|
| B | $e_{n-j}=D_{a+(j-1)b}V$ for $1\le j<n$ |
| C | $e_j=[j]_a V$ |
| F | $e_3=D_a V,\ e_2=(1+D_{2a})V,\ e_1=D_{2a+b}V$ |
| G | $e_2=D_a V$ |

They follow by substituting into each successive row. For instance W F gives the earlier 27, 378, 3732 and 79 constituent formulas including the half-shift. Multiplying by a monomial makes the cyclic relation monic with unit constant term. Over each coset of $T\mathbb Z$ in B,C it leaves one free integer generator. Over each coset of $(T/3)\mathbb Z$ in F,G it leaves two. In particular the quotient is torsion free over $\mathbb Z$.

## Exact sequence

Put $\delta_i=(T-s_i)/2$ and $E_i=[\delta_i]\big(1-[s_i]\big)$, $E=\mathrm{diag}(E_i)$. The class of a centered first singlet is $E_i e_i$, since its two constituents have shifts $\pm\delta_i$ and $[T]$ acts by $-1$. Set $L_{\rm p}=L$ in U, $L_{\rm p}=L^\mathsf{T}$ in W. Then
$$
             L_{\rm p} E=E L.
$$
Indeed in W the ratio of a short and a long entry of $E$ is $[e]_c$. Centering the two constituents removes the phase that would otherwise accompany this ratio. Write $\mathcal P_{\rm p}$ for the analogous quotient by rows of $L_{\rm p}$. Then
$$
 \boxed{0\longrightarrow\mathcal P_{\rm p}
 \xrightarrow{\,E\,}\mathcal P
 \xrightarrow{\rho}\Xi_{\rm ph}\longrightarrow0.}
$$
Here $\Xi_{\rm ph}$ is defined as the free additive group of fundamental loop variables of modulus one, modulo all affine root monomials written additively. This usage requires no identification of blocks of the twisted representation category.

**Identification of the map.** Put $\sigma_V=0$. Down the path from $V$, choose $\sigma_j=\sigma_i+s_i/2\bmod s_j$ at each next vertex $j$. Send $[u]e_i$ to the variable with parameter $\exp(-2\pi i(u+\sigma_i)/s_i)$. In W this convention takes the $e$th power at fixed vertices. A translated row at $i$ projects to a single root centered at $u+\sigma_i-s_i/2$, in additive coordinates. The two positive parameters differ from the center by the factors $Q^{\pm d_i}$. In U the neighboring shifts are the usual powers of $Q$ with exponents $1-m,3-m,\ldots,m-1$ for edge weight $[m]_c$. In W the neighbors are unshifted in the center coordinate, taking the $e$th power towards a fixed vertex and taking *all* $e$th roots towards a moving one. This follows by reducing the shifts $\ell c$ at that edge modulo the neighbor period. These are exactly the monomials in [Hernandez, §4.2, definition of $S^{(i)}_{k,a}$ and Theorem 4.2](https://arxiv.org/pdf/0704.2838#page=37), “Theorem 4.2 (The twisted T-system).” [sheets.py](../soliton_bootstrap_scripts/cartan/sheets.py) checks every entry including center transport by a period.

**Injectivity.** In the commuting square of free row modules with horizontal arrows $L_{\rm p},L$ and vertical arrows $E,E$, the horizontals are injective by their determinants and the verticals by the absence of zero divisors. The latter follows by taking the largest shift of a product. On both vertical cokernels there is one symbol per node per phase modulo its own period. The induced horizontal map is the root map just described. That map is injective as well. On a fixed orbit index the powers of $Q$ by integers, including the finite sheet phases at each layer. In W take the powers before raising to the $e$th power at fixed sites. Irrationality prevents any two layers from coinciding. Each source has its own distinct positive diagonal term one layer up and its negative terms in the same layer. In U use the largest value of layer plus $d_i$ among sources. Each off-diagonal shift is strictly smaller than $d_i$. The term at that maximum on its own node cannot cancel. This argument works for signed coefficients and every finite sum. The kernel-cokernel exact sequence of the square now gives the displayed result. Equivalently, if $v E=u L$, first reduce modulo $E$. Injectivity forces $u=w'E$, hence $v=w'L_{\rm p}$.

All lower monomials of a tensor product have its class modulo root monomials. It follows that the kernel statement applies to any two realizations of the same simple subquotient with the same parameters. Equality in $\Xi_{\rm ph}$ alone is much weaker than isomorphism.

## A falsifiable rank test

Take a single orbit of $V$ under translations by $w,1/e$ in W. In a basis of layers and sheets, the root recurrence is the ordinary two-layer recurrence on the cover, one sheet per moving vertex and a single entry at each fixed vertex. Before imposing bipartite parity there are twice as many basis elements as vertices of the cover. One parity leaves the rank of the cover. In U use powers of $Q$ with the node parity determined by the central and off-diagonal exponents. Equivalently impose the unit period on the cyclic determinant and use $w$ steps on $V$.

| diagram | W with only period of $V$ | W with all periods | U |
|---|---:|---:|---:|
| B | $2n$ | $n+1$ | $2n-1$ |
| C | $2n$ | $2n-1$ | $n+1$ |
| F | 8 | 6 | 6 |
| G | 6 | 4 | 4 |

[orbits.py](../soliton_bootstrap_scripts/cartan/orbits.py) checks the W quotients independently by Smith reduction of the translated shorter periods after eliminating to $V$. The invariant factors are all units or zero through rank 10. The entire lattice on $a,c$ has **four** translates of that orbit. The first count in [integral.py](../soliton_bootstrap_scripts/cartan/integral.py) mixed these with the two parities and its $2N$ assertion for that lattice failed. The corrected test checks both lattice sizes, retaining just the lift function from the first attempt. [Results](../soliton_bootstrap_scripts/cartan/orbits.py). In particular the 79 and the 29 are essential. Ignoring their shorter periods makes even the rank wrong.
