# Fusion of the four soliton species of $f_4^{(1)}$

> This records the early construction. Use [the independent calculation](first.md) for the revised tests and conventions.

14 December 2026 · Codex (GPT-6)

**Result.** In the proposed soliton bootstrap, all ten lowest-breather amplitudes agree with the first, expanded, CDS list on p. 9, including signs. The calculation fixes both Coxeter parameters and the second breather spacing. The equality of block products is exact. The multiplet construction includes numerical steps. The identification with the field theory merits [Conjecture].

**Correction to my earlier calculation.** The correct sign for the top channel of the 27 is $F_{VV}(0)=-1$, as in the published book. In my earlier calculation the function called scalar included an explicit minus sign, but its *value* at zero was $+1$. The factor $\Gamma(t)/\Gamma(-t)$ tends to $-1$. The previous full self-fusion test passed for the negative of that function, hence for $F_{VV}(0)=-1$. The earlier sign recommendation should be dropped. This correction leaves every breather product unchanged.

## 1. Fusions and masses

Write
$$
w=4\pi/\beta^2-1,\quad q=-e^{-i\pi w},\quad T=6w+3/2,\quad
t=T\theta/(i\pi),\quad x=e^{2\pi i t},\qquad
a=w,\quad b=3w+1/2,\quad c=w+1/2 .
$$
Take generic weak coupling, away from pole collisions. The identities then extend meromorphically. The species indices in these notes follow the CDS **particle** numbering, by which breather each soliton produces. Denote the solitons by $U,V,Z,Y$ in that order. The parent $V$ is the lightest soliton. If two identical constituents fuse at $t=p$ the daughter has mass $2M\cos(\pi p/(2T))$. In the outgoing checked residue its constituent offsets are $(-p/2,+p/2)$.

| CDS index | Soliton | Construction in $t$ | $M_i/M_V$ | First singlet $t$ |
|---|---|---|---|---|
| 1 | $U=\mathbf{79}$ | $VV$ at $b$ | $2\cos(\pi b/(2T))$ | $T-1/2$ |
| 2 | $V=\mathbf{27}$ | input, also $VV$ at $2T/3$ | $1$ | $T-1$ |
| 3 | $Z=\mathbf{3732}$ | $UU$ at $c$ | $4\cos(\pi b/(2T))\cos(\pi c/(2T))$ | $T-1/2$ |
| 4 | $Y=\mathbf{378}$ | $VV$ at $a$ | $2\cos(\pi a/(2T))$ | $T-1$ |

The $VV$ input uses lifts $\{a,b,2T/3,T\}$ from §27.7. The angle $c=T/3-a$ for $UU$ follows from the soliton mass pattern. Independently, the corresponding spectral ratio is $-q^{-2}$. The sign change from $q^{-2}$ is allowed in this channel. The residue actually has the required image, as checked below.

In the numbering of [Oh and Scrimshaw, Proposition 4.14, (4.22)](https://arxiv.org/pdf/1802.09253#page=34) the modules $V,Y,Z,U$ have indices $1,2,3,4$. Their (4.22b) includes the exact identification $V(\varpi_3)\simeq V(\varpi_3)_{-1}$, and the proof uses $V(\varpi_4)_x\simeq V(\varpi_4)_y$ for $x^2=y^2$. The paper's denominator variable is the inverse of our ratio. Module parameter origins can also differ by fixed phases. Here every parameter is centred on the physical fusion. The coproduct and the sign intertwiners are checked directly. The sign equivalence belongs to $U,Z$, so on these two legs a shift by $1/2$ is a basis change for the normalized R-matrix. This is a change of spectral parameter at fixed $q$.

Set
$$
H_s=\frac{2T}{w},\qquad H_b=\frac{2T}{w+1/2},\qquad
\frac1{H_s}+\frac1{H_b}=\frac16,\qquad B=\frac{H_b-12}{3}=-\frac1{w+1/2}.
$$
The soliton masses in the order $V,U,Y,Z$ have the CDS mass **ratios** evaluated at $H_s$. For the particles put $u=\pi/H_b$, $v=\pi/H_s$ and $\delta=u-v=\pi/(4T)$. If $h_i$ is the spacing, $m_i=2M_i\sin(\pi h_i/(2T))$. This gives
$$
\frac{m_2}{m_1}=\frac{\cos\delta}{\cos(\pi/6+v)}
=2\cos(\pi/6+u),\qquad
\frac{m_3}{m_1}=2\cos u,\qquad \frac{m_4}{m_2}=2\cos v.
$$
The first identity uses $u+v=\pi/6$. These are exactly the three independent ratios in [Corrigan, Dorey and Sasaki (CDS), (4.1)–(4.2)](https://arxiv.org/pdf/hep-th/9304065#page=8), with $H=H_b$ and $H'=H_s$. Conversely the identity $2/H_s=1/3-2/H_b$ identifies the $VV\to Y$ angle with the particle $22\to4$ angle. The calculation does not use a fit to $H$.

## 2. All ten soliton amplitudes

Use the unique generically normalized checked intertwiner, with coefficient 1 on the product of the two top vectors. Write $S_{ij}(t)=F_{ij}(t)\check R_{ij}(x)$. The following recursion gives both factors and fixes all constants.

For a daughter $D$ let $J:D\to P(-p/2)\otimes P(+p/2)$ be the image embedding. In scattering through $X$ form
$$
(\check R_{PX}(t-p/2)\otimes1)(1\otimes\check R_{PX}(t+p/2))(J\otimes1)
=(1\otimes J)\,g(t)\check R_{DX}(t).
$$
Here and below $R(t)$ abbreviates $R(e^{2\pi i t})$. This is a restriction to the invariant image. A left inverse of $J$ suffices to read the result. No invariant complement is required. For right fusion reverse the placements. Put
$$
v_r(t)=\frac{\sin\pi(r+t)}{\sin\pi(r-t)},\qquad
F_{DX}(t)=g(t)F_{PX}(t+p/2)F_{PX}(t-p/2).
$$
In the next table $g=\prod_{r\in E}v_r$. Empty sets mean 1. Use the same scalar in reverse order.

| Daughter and spectator | Parent pair amplitude to shift | $p$ | $E$ |
|---|---|---|---|
| $UV$ | $VV$ | $b$ | $\{a-b/2,b/2\}$ |
| $YV$ | $VV$ | $a$ | $\{a/2\}$ |
| $UU$ | $VU$ | $b$ | $\varnothing$ |
| $YY$ | $VY$ | $a$ | $\varnothing$ |
| $YU$ | $VU$ | $a$ | $\varnothing$ |
| $ZV$ | $UV$ | $c$ | $\varnothing$ |
| $ZU$ | $UU$ | $c$ | $\{w/2-1/4,w/2+1/4\}$ |
| $ZY$ | $UY$ | $c$ | $\varnothing$ |
| $ZZ$ | $UZ$ | $c$ | $\varnothing$ |

For example the multiplier 1 in the $YY$ row refers to **already normalized** $VY$. If using four $VV$ matrices, include the two earlier $v_{a/2}(t\pm a/2)$ factors. The same point applies to $ZZ$.

### Why these multipliers

Here are the representation-theoretic inputs to the argument. Use the fundamental fusion images, rational normalized R-matrices with triangular Cartan limits, generic uniqueness, and braiding unitarity. For the positive denominator and cyclicity properties see [Oh and Scrimshaw, Theorem 3.10](https://arxiv.org/pdf/1802.09253#page=21), in particular “the zeros of $d_{M,N}(z)$ belong to $\mathbb C[[q^{1/m}]]q^{1/m}$”. Apply this over the generic parameter, then specialize. For $VV$ the simple pole positions in the book follow also from their (4.21). All the arguments below use slopes in $w$ so constant phases in spectral origins do not affect positivity.

1. The top coefficient $g$ can have poles only at the union, with multiplicities, of the shifted parent poles. After removing them the remaining multiset bounds the denominator of the new normalized R. On this induction a zero of $g$ could add a pole only at a reflected position. By reverse unitarity the zeros are negatives of the reverse multiplier poles. All such slopes are negative and excluded by positivity except the reflection of $a-b/2$ in $UV$. For that row use the independent $UV$ denominator bound from (4.27a) of [Oh and Scrimshaw, p. 37](https://arxiv.org/pdf/1802.09253#page=37), with slopes $5/2,9/2$ only. Alternatively the numerical interpolation in routes.py checks the four-denominator form.
2. For $UV$ the pole at $a-b/2$ is forced on each side. The factor at $a$ acts first and the other at $a-b$ is invertible. The first cannot kill the embedded space times the spectator. The support on the constituent touching the spectator spans $V$, as follows by contracting the other constituent with its dual. This gives a nonzero intertwiner into a simple module. The normalized $UV$ matrix is regular at this negative slope, so the pole belongs to $g$.
3. With short roots of square 2 the top weights in the chapter's orthogonal coordinates are $V=(1,0,0,0)$, $U=(1,1,0,0)$, $Y=(3,1,1,1)/2$, $Z=(2,1,1,0)$, with inner product twice Euclidean. The Cartan limit of $g$ at $x=0$ is $q^m$ for $m=(2\lambda_P-\lambda_D,\lambda_X)$. This follows by multiplying the two triangular Cartan diagonals. At infinity the limit is $q^{-m}$ by reverse unitarity. The two finite divisors have equal size. The ratio of the limits is the product of the zeros over the product of the poles. Therefore the sum of the pole slopes and the reflected zero slopes is $m$.
4. The only nonzero $m$ are 2, 1, 2 in rows $UV,YV,ZU$. For $UV$ the mandatory slope $-1/2$ and the next smallest $3/2$ force both subsets. For $YV$ the smallest is $1/2$. For $ZU$ the spectator $U$ makes $g$ half-periodic, since the basis conjugations on it cancel in the top coefficient. The smallest pair has slope $1/2$ twice. All other rows have positive candidate slopes and $m=0$. The limits fix even the sign since $v_r|_{x=0}=-e^{-2\pi i r}$. The enumeration in multipliers.py and the independent matrix products on the top channels in top.py check these steps.

## 3. Gamma reduction and signs

Use
$$
h_z(t)=\frac{\Gamma(z+t)}{\Gamma(z-t)},\qquad
D_y(t;T)=h_{1+y}(t)\prod_{k=1}^{\infty}
  \left[h_{kT-y}(t)h_{kT+1+y}(t)\right]^{(-1)^k}.
$$
Use half weight on the last even $k$ in the logarithm before passing to the limit, or equivalently Euler average the alternating logarithms. This follows by taking the odd part in $t$ of the regularized logarithm of the chapter's product and reflecting the sine with the first Gamma. Keep $h_0(t)=-h_1(t)$. Thus $D_T(0)=-1$, while $D_y(0)=1$ for the other positive lifts below $T$.

Write $F_{ij}=\prod_{y\in L_{ij}}D_y$. Begin with $L_{VV}=\{a,b,2T/3,T\}$. In each row of the recursion take both shifts $\pm p/2$ of the parent multiset and remove one copy each of $r,T+r$ for every $r\in E$. This follows from
$$
D_y(t+p/2)D_y(t-p/2)=D_{y+p/2}(t)D_{y-p/2}(t),\qquad
D_r(t)D_{T+r}(t)=h_{1+r}(t)/h_{-r}(t)=1/v_r(t).
$$
The second equality telescopes in the index $k$ and uses reflection. In the symmetric cutoff the leftover endpoint logarithms vanish by $\log h_{K+c}(t)=2t\log K+O(1/K)$. This prescription reproduces the entire table. In particular $F_{ii}(0)=-1$ and $F_{ij}(0)=1$ for $i\ne j$.

For a quick example,
$$
\begin{aligned}
L_{UV}&=\{5w/2+1/4,5w/2+3/4,9w/2+3/4,9w/2+5/4\},\\
L_{UU}&=\{w,w+1/2,3w+1/2,3w+1,4w+1/2,4w+1,T-1/2,T\}.
\end{aligned}
$$
In the $UU$ row $c=w+1/2$ is at the top of a pole tower. The scalar is finite and nonzero there for generic $w$. Of the four elementary matrix arguments $c+b,c,c,c-b$ only $c+b=2T/3$ is at a pole. The restriction leaves a nonzero residue of rank 3732. For the $UU$ singlet at $T-1/2$ the only singular elementary argument is $T-1/2-b=b$.

For all pairs involving $U$ or $Z$ the lifts group into pairs $\{y-1/2,y\}$. They give
$$
D_{y-1/2}(t;T)D_y(t;T)=D_{2y}(2t;2T).
$$
Indeed, duplication gives the powers of two with total exponent proportional to $1+2\sum_{k\ge1}(-1)^k=0$ in the same cutoff. For fusion on leg $i$ let $C_{ij}^{[i]}$ denote the multiset of upper endpoints of these pairs when $h_i=1/2$. Use the whole $L_{ij}$ when $h_i=1$. Thus a mixed channel can be evaluated with either spacing depending on which leg is fused.

## 4. Why these first singlets are simple and rank one

At generic $q$ use normalized regularity $\check R_{ii}(1)=I$ on identical fundamental modules. One way to see it is cyclicity of the top vector at ratio 1 by the denominator criterion in Theorem 3.10 above. The checked matrix fixes that vector and intertwines the identical actions. Combined with $F_{ii}(0)=-1$ the unpermuted scattering at zero is $-P$. Ordinary crossing at $t=T$ then gives a finite nonzero operator of rank one, since $P^{t_1}$ has rank one. This uses the bootstrap crossing convention of the chapter. Crossing passes to each fused module by reversing the two dual factors and applying constituent crossing. The dual pairing on the image is induced from the reversed product pairing through the residue. Its nondegeneracy was checked on all four modules in modules.py.

For $h_i=1$ the normalized matrix repeats at $t-h_i$. For $h_i=1/2$ conjugate on the shifted leg by the sign intertwiner of the module. Uniqueness and top normalization leave no scalar in this transformation. It follows near $t=T-h_i$ that $S_{ii}(t)$ is equivalent up to fixed invertible maps to
$$
\frac{F_{ii}(t)}{F_{ii}(t+h_i)}S_{ii}(t+h_i).
$$
Put $d_i=(T-h_i)/2$ and define
$$
(y)=\frac{\sin(\pi(t+y)/(2T))}{\sin(\pi(t-y)/(2T))},\quad
P_y=(y)(T-y),\qquad
K_{ij}(t)=\frac{F_{ij}(t+d_i)}{F_{ij}(t+d_i+h_i)}
=\prod_{y\in C_{ij}^{[i]}}P_{y-d_i}(t).
$$
For unit spacing the Gamma recurrence leaves the two linear factors at $t+d_i-y$ and $t+d_i+1+y$ and their alternating translates by $T$. Euler's sine product yields their two cotangents, giving $P_{y-d_i}$ in the full product. For the half step, apply the same calculation after duplication. All multisets used here have even cardinality. The numerical check in scalars.py fixes any constant sign independently.

For $i=j$ the scalar ratio in the transport formula is $K_{ii}(t-d_i)$. The single endpoint $y=T$ gives a simple pole at $t=2d_i$. No other block contributes there for generic $w$. Hence the residue is rank one, including for $Z$. The only possible affine singlet argument is the dual parameter up to an isomorphism of the module. There is no earlier positive step from $T$ than the ones listed here. For example, any shorter spectral period of a normalized matrix would preserve its pole set. The $VV$ and $YV$ denominators have a single pole at their smallest slope, while $UV$ and $ZV$ have at most a sign pair there. The terminal self-channel poles give the same check. We use the fundamental-module identifications above. The numerical test evaluates the transported scalar at displacements $10^{-5}$ and $10^{-6}$ and obtains ratios between 9.9998 and 10.0002. The rank calculation for the largest two singlets uses the crossed permutation and transport. It avoids forming the enormous square matrix on $Z\otimes Z$.

## 5. Full lowest-breather S-matrix

Contract the two constituents through a spectator $j$. Increasing the upper argument by $h_i$ turns the separation into $T$. At separation $T$ the two factors on the singlet cancel by crossing and braiding unitarity. Undoing this shift changes the normalized R only by the sign intertwiner, absorbed by the singlet vector. The remaining scalar is $K_{ij}$ above. The second fusion therefore gives
$$
S_{\mathcal B_i,j}(t)=K_{ij}(t),\qquad
S_{\mathcal B_i\mathcal B_j}(t)=K_{ij}(t+d_j)K_{ij}(t-d_j).
$$
This is independent of the choice of which breather to fuse first. To check it without any fitting, replace each $(y)$ under the two shifts by $(y+d_j)(y-d_j)$, reduce modulo $2T$, use $(-y)=(y)^{-1}$, $(0)=1$ and $(T)=-1$. Keep all multiplicities and the constant sign.

For the comparison use the [expanded CDS products on p. 9](https://arxiv.org/pdf/hep-th/9304065#page=9). For instance the source line for the new lightest particle is
$$
S_{11}(\Theta)=[1]_0[H/3+1]_0 .
$$
Set $H=H_b$, $u_0=T/H=w/2+1/4$. Then in these units
$$
[x]_0=\frac{P_{u_0(x-1)}P_{u_0(x+1)}}
 {P_{u_0(x-1)-1/2}P_{u_0(x+1)+1/2}}.
$$
As a worked check, the compressed $UU$ endpoints are $w+1/2,3w+1,4w+1,T$. The diagonal shifts give $\prod_y P_y/P_{y+1/2}$ on these endpoints. Reflect $3w+1$ to $3w+1/2$, $3w+3/2$ to $3w$ and $4w+1$ to $T/3$. This is precisely $[1]_0[H/3+1]_0$, with $P_T/P_{T+1/2}=-P_{1/2}$. The pole that was missing in the $27$ channel is present in the $79$ channel.

All ten comparisons below have **zero difference of signed block multisets**, in both orders. The final column gives the maximum relative error of separate matrix-based numerical checks over $(w,t)=(\sqrt2,0.17-0.48i),(e,-0.22+0.57i)$. Each table entry is one scattering amplitude between the lowest singlets.

| CDS | Parents | Uncancelled blocks counting multiplicity | Matrix check |
|---|---|---:|---:|
| 11 | 79, 79 | 14 | $6.3\,10^{-12}$ |
| 12 | 79, 27 | 8 | $6.1\,10^{-12}$ |
| 13 | 79, 3732 | 20 | $2.2\,10^{-11}$ |
| 14 | 79, 378 | 16 | $1.4\,10^{-11}$ |
| 22 | 27, 27 | 14 | $9.9\,10^{-12}$ |
| 23 | 27, 3732 | 16 | $2.8\,10^{-11}$ |
| 24 | 27, 378 | 24 | $1.6\,10^{-11}$ |
| 33 | 3732, 3732 | 30 | $2.1\,10^{-11}$ |
| 34 | 3732, 378 | 32 | $5.3\,10^{-11}$ |
| 44 | 378, 378 | 38 | $2.8\,10^{-11}$ |

The exact check in exact.py stores lifts as integer pairs in units of $1/4$ and signed block arguments in units of $1/8$, representing linear functions of $w$. The CDS side is generated separately from the first product list using $8T/H=4w+2$ and $8TB/H=-4$. See exact.log for every nonzero exponent.

## 6. Other fusion checks and scope

The soliton triangles in mass order are the four self-couplings, $VVU,VVY,UUZ,VUY,VYZ$. The mixed angles in $t$ units follow from the cosine law with the masses of §1.

| Incoming | Output | $t$ | Numerical rank at $w=\sqrt2$ |
|---|---|---|---:|
| $VV$ | $V$ | $2T/3$ | 27 |
| $VV$ | $U$ | $b$ | 79 |
| $VV$ | $Y$ | $a$ | 378 |
| $UU$ | $Z$ | $c$ | 3732 |
| $UV$ | $Y$ | $(T-a)/2$ | 378 |
| $YV$ | $U$ | $2T/3+a/2$ | 79 |
| $YV$ | $Z$ | $3a/2$ | 3732 |
| $UU$ | $U$ | $2T/3$ | 79 |

In particular the $UU$ and $YV$ results for $Z$ agree in every weight multiplicity. The rank checks in routes.py verify weight data, not an explicit change of basis between those two embeddings. The direct construction uses $UU$. The other orientations follow kinematically from the same triangles. For each directed fusion $i+j\to k$ tested against a breather $\mathcal B_n$, shift the two constituent factors by $T-t_{ik}^{j}$ and $-(T-t_{jk}^{i})$. Their product equals the single $K_{nk}$ for **all 25 ordered fusions and four spectators**. The exact comparison in triangles.py uses the numerator and denominator sine factors separately, allowing unequal shifts.

These tests establish the proposed fundamental constructions and the full lowest-breather comparison. They do not give a classification of the other physical-strip poles, a Coleman–Thun analysis, or a matrix-level bootstrap proof for every orientation of every triangle. In particular the scalar checks on $YYY$ and $ZZZ$ alone do not give simple-pole interpretations. The analytic argument assumes the fundamental affine images and the usual fusion and crossing properties. It does not show the uniqueness of this S-matrix for the Lagrangian.
