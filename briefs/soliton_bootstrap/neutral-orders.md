# Orders of the two exchanges

15 December 2026 · Codex (GPT-6)

Continuation of [the two triangles](exchange.md).

## 5. The order of the physical pole

Return to $t=T\theta/(i\pi)$. Write $\operatorname{pord}$ for the signed order, positive at poles. For the diagonal neutral amplitude of node $i$ and level $m$ in the W family (untwisted Toda with the non-adjacent twisted quantum group), the result is
$$
\boxed{\begin{aligned}
 \operatorname{pord}_{s_i} S_{i_m i_m}
   &= 1+\mathbf1_{m>1}=\#\operatorname{ind} V,\\
 \operatorname{pord}_{w+1-s_i} S_{i_m i_m}
   &=\mathbf1_{i<n}+
      \begin{cases}
       0&i=1,\\
       \min(m,r_{i-1}/r_i)&i>1
      \end{cases}
       =\#\operatorname{ind} W .
\end{aligned}}                                                       \tag{3}
$$
Here $\#\operatorname{ind}$ counts summands with multiplicity. Use $m s_i<T$ for the incoming breather. The identities are meromorphic under the stated cabling prescription. They can hold even when a middle label fails a mass or strip test. They do not assert that the middle terms simultaneously propagate.

### Why the categorical count has this value

Use the ordinary degree-zero derived Euler form $\chi$ of the order. In each triangle $A\to M\to B\to A[1]$ of (1) the first object is at the higher angle. Then
$$
               \chi(A,B)-\chi(B,A)=\chi(M,B)=\#\operatorname{ind} M .
$$
Indeed $\chi(N,N)=1$, $\chi(B_0,N)=-1$, $\chi(N,B_0)=\mathbf1_{m>1}$ by the two-term projective resolution. For the second triangle $\chi(N,D B_0)=\chi(B_0,N)$ by Serre duality. Each predecessor summand of $W$ contributes one to $\chi(W,N)$. Its initial degree $jr_i$ occurs once at vertex $i-1$ of $N$ and its relation degree $jr_i+\ell_j r_{i-1}$ is beyond the last occupied site. For the successor term $L[-1]$, the only contribution comes from the arrow $i+1\to i$ in the vertex-arrow resolution. It gives the ordinary local Euler pairing over $R_i$ of $L_{i+1}$ restricted to $R_i$ with the length-$m$ string at $i$. The arrow sign cancels the cohomological shift. The restricted source consists of length-$m$ strings starting at $r_{i+1}-r_i,2r_{i+1}-r_i,\ldots,0$. Only the one at zero has any overlap in degrees divisible by $r_i$ and contributes one.

### Direct verification from the scalar

Here is a separate proof of (3) using the deformed Cartan numerator. It requires no assumption identifying an extension group with a physical pole. Use formal shifts $u=[w]$, $x=[1/e]$ and $[T]=u^r x^b$. Work modulo $[2T]=1$ for angular divisors. Put $D_j=1+x+\cdots+x^{d_j-1}$ in this calculation only. Let $C_{ij}=\mathbf1_{i\le j}D_j$, let a star transpose and invert $x$, and put
$$
              A=-C^{-1}C^*,\qquad M_k=CA^{-k}.
$$
The diagonal raw soliton endpoint polynomial is $\sum_{k=0}^{r-1}u^{k+1}(M_k)_{ii}$ by [the graded matrix calculation, equation (1)](period.md). One way to obtain it is to expand $(1+u^r x^b)C(I-uA^{-1})^{-1}$, which terminates by $A^r=-x^{-b}I$, then multiply by $u$.

For the first singlet set $a=w/2,\ c=1/(2e),\ z_0=a+1/2$, and write $[j]_c$ for the centred $j$-term string of step $2c$. The [particle numerator](singlet.md) on the diagonal is the raw polynomial times $[-a][e]_c/[d_i]_c^2$. Its reflection about $T/2$ gives the same numerator. For the [meromorphic half of the neutral amplitude](primitive.md) multiply the numerator minus its inversion by $[-z_0+c]-[-z_0-c]$. Inversion here acts on both shift variables. Each leg of an $m$th breather supplies the symmetric $m$-term string with spacing $s_i$. Therefore the signed half-divisor is
$$
 \mathcal E=(1-[T])\sum_{k=0}^{r-1}u^k\,\frac{(M_k)_{ii}}{D_i}\,
           (1-x^{-r_i})\sum_{j=1-m}^{m-1}(m-|j|)x^{j r_i}.
                                                                    \tag{4}
$$
In fact $[-a]\big([-z_0+c]-[-z_0-c]\big)[e]_c/[d_i]_c^2=u^{-1}(1-x^{-r_i})/D_i$. The full pole order at a shift is its coefficient in $\mathcal E$ minus the coefficient at the opposite shift. Irrationality makes the only identification the indicated $2T$ period.

The last two factors in (4) have coefficient $+1$ at $x^{j r_i}$ for $0\le j<m$, and $-1$ for $-m\le j<0$, zero elsewhere. In degree zero of $u$ this gives the first line of (3). For the second line consider $u x^{d_i-1}$, using $d_i-1=e-r_i$. Matrix multiplication gives
$$
 \frac{(M_1)_{ii}}{D_i}=
   \mathbf1_{i>1}x^{d_{i-1}-1}D_i/D_{i-1}
      -x^{d_i-1}
      +\mathbf1_{i<n}x^{d_i-1}D_{i+1}/D_i .
$$
Drop missing neighbour terms. The left contribution at the required exponent is $\min(m,r_{i-1}/r_i)$ when present. At the lacing jump the $e$ monomials contribute in turn up to $m$. The right contribution is one when present, since at the jump only the constant term of $D_{i+1}/D_i$ lies on the lattice of multiples of $r_i=e$. The middle contribution is $-1$. The reverse coefficient is $-1$ since $M_{r-1}=x^b C^*$ and $D_i(x^{-1})=x^{1-d_i}D_i(x)$. Subtraction proves the formula including ranks two and three.

### Independent exceptional checks

For [CDS pp.7–9](https://arxiv.org/pdf/hep-th/9304065#page=7) the input includes the $G_2$ line “$S_{11}(\Theta)=\{1\}_0\{H/2\}_{1/2}\{H-1\}_0$” and the $F_4$ line “$S_{11}(\Theta)=[1]_0[H/3+1]_0$”. The script [checks.py](../soliton_bootstrap_scripts/neutral/checks.py) expands all six diagonal amplitudes directly in the two coordinates $T,1$ over the rationals. On either string through a tested pole $u_*$ it collects the signed orders $a_j$ at $u_*+js_i$. Cabling gives $\sum_j(m-|j|)_+ a_j$. For example for particle 1 of $G_2$ at the horizontal opening the coefficients at $j=-3,-1,0,1$ are $-1,1,1,-1$. Hence
$$
           m-(m-3)_+=\min(m,3).
$$
For particle 3 of $F_4$ the answer is $2m-(m-1)_+-(m-2)_+=1+\min(m,2)$. This is why the double edge can also yield a cubic pole at an interior node.

The results include 576 exact pole orders through level 48 with a check of the affine tails, 7,680 comparisons with the explicit $T$-system indices and 2,922 tests of complex momentum addition using the CDS mass functions. The absolute level cutoff is imposed on the inputs of the momentum tests. The other tests use formal levels. The code does not use any earlier project scripts.

## 6. Interpretation and scope

The fixed algebra, its torsion objects and its grading exist without a coupling. The Toda character maps the two different lifts to two different openings. Even when one formally forgets $D$ in the exchange labels, a physical momentum does not usually descend through that identification. This is one reason the numerical pole order and the dimension of the extension space can differ. In (1) each connecting space is one-dimensional, yet the pole may be cubic.

[Oota](https://arxiv.org/abs/hep-th/9706054) already introduced a “q-deformation” of a Coxeter element in non-simply-laced Toda theory. [Fujita and Murakami](https://arxiv.org/pdf/2109.07985#page=1) treat deformed Cartan matrices through “bigraded modules over the generalized preprojective algebras of Langlands dual type”. Here the question is how the two lifts of a labelled exchange relate to the full scalar breather divisor. This is different from computing the pole order of the normalized quantum affine $R$-matrix. The singlets have trivial quantum affine image.

The unresolved question is whether a stability condition on the graded category selects the physical middle terms, and whether a multi-summand middle term controls an actual Coleman–Thun resolution, including its leading coefficient. The calculations here do not answer either question.
