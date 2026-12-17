# The second singlet of the proposed $f_4^{(1)}$ soliton bootstrap

15 December 2026 · Codex (GPT-6)

[Stage 91 question](../soliton_bootstrap.md) · [first-breather calculation](first.md) · [reproduction](second-checks.md)

**The 27 passes.** At $t=T-2$ the proposed checked amplitude has a simple pole with a rank-one affine singlet residue at both tested couplings. I obtained the singlet pairing symbolically. The full scattering map on a 27 spectator has the predicted phase. Two first breathers also fuse onto this line in the constituent description. Below I give the normalization, which makes the test sensitive to the sign of the residue as well as its rank. [The other parents](parents.md) use the same second-level convention.

Here $V=27$, $U=79$, $Y=378$ and $Z=3732$. Write $B_{D,n}$ for the $n$th singlet of parent $D$. The subject here is **level two**, starting with $B_{V,2}$. The label 2 in the continued CDS particle amplitude $S_{22}$ already belongs to $B_{V,1}$.

## 1. What was tested

Use $q=-\exp(-i\pi w)$, $T=6w+3/2$, $t=T\theta/(i\pi)$ and $x=\exp(2\pi i t)$. Take the $j=0$ vector scalar with ends
$$
 A=\{w,3w+1/2,4w+1,T\},\qquad F(0)=-1,\qquad \check S(t)=F(t)\check R(x).
$$
The coproduct is $\Delta E_i=E_i\otimes1+K_i\otimes E_i$ and $\Delta F_i=F_i\otimes K_i^{-1}+1\otimes F_i$, with homogeneous evaluation on node zero. The checked matrix exchanges the spectral parameters and fixes the product of the top vectors before multiplication by $F$. The proposed fusions, crossing and absence of extra scalar factors are hypotheses. The following calculations do not require a positive inner product.

Use the [previous generator construction](../soliton_bootstrap_scripts/first/braid.py) to rebuild $\check R=N/D$ in weight spaces, $D(x)=\prod_{y\in A}(x-e^{2\pi i y})$. This assumes the proposed simple denominator bound. The numerator has degree at most four. Five cyclic solves determine it. Additional polynomial intertwining checks include the four special ratios. The numerical tests use $w=\sqrt7$ and Euler's number $e$ independently. Auxiliary Hermitian projections extract coordinates only. The incoming functional in the residue is bilinear.

### Pole order

Let $t_2=T-2$, $X=\exp(2\pi i T)=-q^{-12}$. The root of $D$ at $X$ is simple at generic $q$. Use $h_z(t)=\Gamma(z+t)/\Gamma(z-t)$. The end $y$ contributes
$$
 h_{1+y}(t)\prod_{k\ge1}[h_{kT-y}(t)h_{kT+1+y}(t)]^{(-1)^k}.
$$
At $t_2$, all Gamma arguments with a nonzero coefficient of irrational $w$ avoid the nonpositive integers. For $y=T$ the potentially coincident arguments with negative $t$ shift include $1+T-t_2=3$ and $2T-T-t_2=2$, both regular. The latter was zero at $T$. [orders.py](../soliton_bootstrap_scripts/second/orders.py) counts every term with $k\le3$ and checks positivity of the remaining arguments by their slopes and values at $w=2$. The scalar orders, with poles positive, are $-1,0,0$ at $T,T-1,T-2$. [Calculation](../soliton_bootstrap_scripts/second/orders.py).

At the exact contact [common.py](../soliton_bootstrap_scripts/second/common.py) evaluates the first Gamma and sine together by reflection,
$$
 \frac{\Gamma(t-y)}{\Gamma(-y)}\frac{\sin\pi(t-y)}{\sin(-\pi y)}
 =\frac{\Gamma(1+y)}{\Gamma(1+y-t)} .
$$
This avoids numerical multiplication of zero by infinity. The regularised tail is recomputed at two cutoffs. Off contact I also used the original unreflected Gamma product. In the $t$ coordinate the full leading matrix is
$$
 L=\operatorname{Res}_{t=t_2}\check S(t)
   =\frac{F(t_2)N(X)}{2\pi i X D'(X)}.
$$

## 2. The line and the incoming map

Regard the outgoing cup as a matrix $C$ with row-major vectorisation. At the singlet the lower evaluation comes first in the image. With $x_i=X$ for $i=0$ and 1 otherwise, its equations are
$$
 x_i^{-1}E_iC+K_iCE_i^{\mathsf T}=0,\qquad
 x_i F_i C K_i^{-1}+CF_i^{\mathsf T}=0,\qquad K_i C K_i=C .
$$
The basis consists of 24 nonzero weights and three zero vectors. Put $C_{v,-v}=c_v$ and normalise $c_{(2,0,0,0)}=1$ in doubled coordinates. For $u=v+\alpha_i$ with both weights nonzero,
$$
 c_u=-x_i^{-1} q^{-(u,\alpha_i)} c_v ,
$$
where the inner product is half the Euclidean product of the doubled coordinates. The graph of these steps reaches all 24 weights. In zero-weight order $0,3,4$ set
$$
 G=\begin{pmatrix}q+q^{-1}&0&1\\0&q+q^{-1}&1\\1&1&q+q^{-1}\end{pmatrix}.
$$
The three values $x_i c_{\alpha_i}$ all equal $-q^{10}$. The remaining equations force $C_{00}=q^{12}G^{-1}$, where $00$ denotes the whole zero-weight block. Its determinant is $q^{39}/[(q^2+1)(q^4+1)]$. Hence there is exactly one line, with a nondegenerate pairing for generic $q$. [invariant.py](../soliton_bootstrap_scripts/second/invariant.py) verifies every generator equation over $\mathbb Q(q)$ for the cup and the incoming cap $C^{-1}$. [Calculation](../soliton_bootstrap_scripts/second/invariant.py).

Independently [vector.py](../soliton_bootstrap_scripts/second/vector.py) solves both null systems numerically in total weight zero and compares their outer product with $L$ across all 169 weight sectors. The cap acts by transpose. For transport I used the left singular vector of the **measured numerator**.

| Quantity | $\sqrt7$ | $e$ |
|---|---:|---:|
| $F(T-2)$ | −264.695012581 | −441.795130915 |
| Largest singular value of $L$ in this basis | 21850.51 | 38590.66 |
| Second divided by first singular value | $3.95\,10^{-15}$ | $7.97\,10^{-15}$ |
| Relative error against symbolic cup times cap, allowing one coefficient | $1.68\,10^{-14}$ | $1.84\,10^{-14}$ |
| Relative error of $h\check S(t_2+h)$ at $h=\pm10^{-9}$, maximum | $7.99\,10^{-9}$ | $1.08\,10^{-8}$ |

The full two-sided errors decrease linearly in $|h|$ through $10^{-5},10^{-7},10^{-9}$. [Detailed output](../soliton_bootstrap_scripts/second/vector.py). The analytic formula for the cup alone would not exclude other components in the image.

## 3. Absolute coefficient and relation to the first breather

Normalise by the ordinary matrix inverse, so that the contraction of a cup and cap along one leg is the identity. Define
$$
 \mathcal C=\operatorname{vec}(C)\operatorname{vec}(C^{-1})^{\mathsf T}.
$$
Under crossing, regularity $\check S(0)=-I$ gives $\check S(T)=-\mathcal C$. One can fix the sign by transporting the annihilating cup through a spectator with constituent arguments $0,T$. The first crossing at $T$ followed by $-I$ must return the spectator times the cup. Period one of $\check R$ then predicts
$$
 L=\lambda\mathcal C,\qquad
 \lambda=-\frac{F(T-2)}{F'(T)},\qquad
 F'(T)=\frac{\pi}{\sin\pi T}\prod_{y\in A\setminus\{T\}}\frac{\sin\pi(T-y)}{\sin(-\pi y)}.
$$
The derivative follows from $F(u)F(u+T)=c(u+T)/c(-u)$ with $c(u)=\prod_{y\in A}\sin\pi(u-y)$ and $F(0)=-1$. The measured values of $\lambda$ are **736.232189975** and **801.790121392**, respectively. The conversion to $-i\operatorname{Res}_\theta$ multiplies a $t$ residue by $\pi/T$. $\lambda$ is neither the trace nor the largest singular value.

There is another normalization check for every parent $D$. Let $s$ be its spectral step, $d_1=(T-s)/2$ and $K=K_{DD}$ the first singlet against its parent. Write $a=\operatorname{Res}_{v=d_1}K(v)$. Since $K(v)=F_{DD}(v+d_1)/F_{DD}(v+d_1+s)$, two consecutive ratios give
$$
 \lambda_D=-K(d_1-s)a.
$$
The first-neutral amplitude is $K(t-d_1)K(t+d_1)$. Using $K(T-v)=K(v)$ and inversion, its residue at $t=s$ is $-a/K(d_1-s)$. Consequently
$$
 \boxed{\lambda_D=K(d_1-s)^2\operatorname{Res}_{t=s}S_{B_{D,1} B_{D,1}}(t)}.
$$
[The numerical comparison](../soliton_bootstrap_scripts/second/strength.py) uses the four-parent matrix coefficients and raw constituent Gamma factors on one side and the shifted blocks on the other. It checks the sign as well as the magnitude.

### Direct four-vector check

At the first-neutral contact $t=1$ the four vector gaps are $T,1,1,2-T$. Their scalar pole orders are $-1,1,1,0$. The middle contraction of two independently computed first cups gives $C_1 M_T C_1$, with $M_T$ the annihilating cap. The remaining two vectors have gap $T-2$ in the outgoing order. The resulting pairing agrees with $C$ up to scale, with relative errors below $2.6\,10^{-14}$. The equality of masses follows from
$$
 2m_{V,1}\cos(\pi/(2T))=2M_V\sin(\pi/T)=m_{V,2}.
$$

A bare braid pole at the first crossing could raise the order to two. At the two central crossings $\check R(1)=I$ in the angular variable. The last braid at $2-T$ kills the reassembled crossing cup by inversion at the opposite ratio. [same_state.py](../soliton_bootstrap_scripts/second/same_state.py) checks the vanishing and evaluates the finite term by the product rule on all four legs. Multiplying by the Gamma residue gives the simple-pole coefficient of the continued CDS $S_{22}$ at $H_b=2T/(w+1/2)$ to relative errors $9.31\,10^{-10}$ and $3.52\,10^{-12}$. The values of $-i\operatorname{Res}_\theta$ are $0.4279442561$ and $0.4140847878$. [Calculation](../soliton_bootstrap_scripts/second/same_state.py) includes two-sided scaling. In the more poorly conditioned $\sqrt7$ case cancellation noise increases in the averaged estimate at $10^{-5}$, so the reported fit uses the analytic braid derivative.

## 4. Scattering through a 27 spectator

Put $d_2=(T-2)/2$. With $J$ the measured cup column the checked transport is
$$
 (\check S(t-d_2)\otimes I)(I\otimes\check S(t+d_2))(J\otimes I)
  =K_{VV}(t-1/2)K_{VV}(t+1/2)(I\otimes J).
$$
Here $K_{VV}$ is the **first** mixed scalar. The product equals $F(t+d_2)/F(t+d_2+2)$ and is predicted before any fit. At $t=0.191-0.234i,-0.322+0.177i,-0.143i$ the largest relative error for the full map in either orientation is below $4.6\,10^{-12}$. Replacing the right side by a single first-level factor fails. Scattering the second state against $B_{V,1}$ and $B_{V,2}$ also gives the corresponding two and four shifted CDS $S_{22}$ products, with errors below $5\,10^{-13}$ at the first sample. [Numerical checks](../soliton_bootstrap_scripts/second/vector.py).

For an additional check put $u=t-d_2$, $z=\exp(2\pi i u)$ and $a_y=\exp(2\pi i y)$. The bare braids have arguments $z,Xz$. On multiplying through by both denominators the target is
$$
 X^2 D(z)\prod_{y\in A}(1-a_y z)\,(I\otimes J).
$$
This follows by multiplying $c(-u)/c(u+T)$ by $D(z)D(Xz)$. [coefficients.py](../soliton_bootstrap_scripts/second/coefficients.py) tests all nine matrix coefficients in both orientations. The largest coefficient error divided by the largest target coefficient is below $4.9\,10^{-13}$ at the two deformations. This tests the rapidity dependence of the rational part beyond the sampled points, with floating-point coefficients. [Calculation](../soliton_bootstrap_scripts/second/coefficients.py).

## Scope

The proposed second singlet passes the matrix, mass and scalar tests. The nonzero pole is an algebraic fact at the tested parameters within this amplitude. Identifying it as an asymptotic particle still requires a physical argument. In particular neither the sign nor agreement between the two fusion routes excludes a competing on-shell explanation.
