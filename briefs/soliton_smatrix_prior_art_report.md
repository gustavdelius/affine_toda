# Referee report on prior art for the soliton S-matrices

**Date** 14 December 2026  
**Referee** OpenAI Codex (GPT-6)  
**Commit reviewed** `18e92625cbaf31382322a1ae06ac04d6692bf8e4`  
**Scope** `appendices/E-original-results.qmd:21–26` and the corresponding claims in Part VI. Line numbers below refer to this commit. The report gives proposed wording for Claude to verify and integrate. No book files have been changed.

## Decision for the editor

**Wrong as written.** Appendix E says “Among the non-simply-laced theories, $c_n^{(1)}$, $a_{2n-1}^{(2)}$, $e_6^{(2)}$ and $f_4^{(1)}$ had no soliton S-matrix in the literature.” Both series have published rank-two exceptions. The two bullet points immediately below already restrict the proposed new results to $n\ge3$. Preserve that distinction throughout.

For priority I counted an explicit proposal for the scattering of even **one** soliton multiplet with itself, at generic imaginary coupling, with its rapidity dependence and scalar factor. A conjectured proposal counts. Completeness of the bootstrap for all species is a separate question. I distinguished the Toda algebra from the **dual** quantum affine charge algebra, and the unrestricted solitons from particles, breathers and restricted kinks.

| Item | Verdict | What the evidence supports |
|---|---|---|
| $c_n^{(1)}$ | **Wrong** at $n=2$. **Unclear** as an absolute priority claim for $n\ge3$. | The spinor R-matrix and a conditional all-orders mass prediction predate the book. I found no earlier explicit higher-rank physical scalar or set of six $c_3^{(1)}$ amplitudes. |
| $a_{2n-1}^{(2)}$ | **Wrong** at $n=2$. **Unclear** as an absolute priority claim for $n\ge3$. | The spinor R-matrix was known. The regime-I lattice equations already encode the scalar phase under a stated channel identification. I found no earlier paper assembling the general spinor S-matrix. |
| $e_6^{(2)}$ | **Correct** attribution of the $\mathbf{26}$ R-matrix. **Unclear** as an absolute priority claim for the amplitude. | The normalized eigenvalues are in Delius, Gould and Zhang. I found no earlier choice of the physical scalar matching Chapter 25. |
| $f_4^{(1)}$ | **Correct** attribution of the $\mathbf{27}$ R-matrix. **Unclear** as a universal negative about the S-matrix. | The old graph reproduces all four pole ranks after a node correction. I found no satisfactory earlier quantum amplitude. Chapter 26 itself reports an obstruction. |

The strongest additional result is the **all-rank identity of two scalar kernels** in §3 below. Vernier, Jacobsen and Saleur (VJS) perform the scattering comparison at rank two. The extension below is my calculation from their equations. Do not attribute that calculation to them. It gives a substantially stronger check than agreement of masses alone. It does not justify a [Theorem] upgrade or establish the continuum identification.

## 1. The rank-two exceptions

The finite root systems $B_2$ and $C_2$ agree after a rotation, common rescaling and node interchange. The highest long roots correspond, so the untwisted affine diagrams agree. Transposing the Cartan matrices gives the twisted pair $a_3^{(2)}\simeq d_3^{(2)}$. On the representation side the four-dimensional $C_2$ defining representation is the $B_2$ spinor. The tensor square has dimensions $10+5+1=16$. This also identifies which earlier amplitude to compare.

* **$c_2^{(1)}\simeq b_2^{(1)}$.** [Gandenberger, MacKay and Watts, §6.1, (6.1)–(6.3)](https://arxiv.org/pdf/hep-th/9509007v2#page=12) give $S_{a,b}$ for $a+b\le n$. Their (6.3) reads $S_{a,b}(\theta)=F_{a,b}(\mu(\theta))k_{a,b}(\theta)\,\tau_{21}\check R^{(TPG)}_{a,b}(x_{a,b},q)\tau_{12}^{-1}$. Thus $a=b=1,n=2$ is included and [equation (6.11)](https://arxiv.org/pdf/hep-th/9509007v2#page=14) supplies $F_{1,1}$. Their rapidity scale is $n\lambda=2(4\pi/\beta^2-3/4)=2\omega+1/2$, exactly Chapter 23 at $n=2$.
* **$a_3^{(2)}\simeq d_3^{(2)}$.** [Gandenberger and MacKay, §3, (10)](https://arxiv.org/pdf/hep-th/9506169v2#page=8) say “the overall scalar factor $F_{a,b}(\mu(\theta))$ will be constructed below.” They give $F_{1,1}$ in [equation (18)](https://arxiv.org/pdf/hep-th/9506169v2#page=10). With longest root squared 4, $\omega=2\pi/\beta_{\rm lit}^2-1$. Their $(n+1)\lambda/2$ is $3(4\pi/\beta_{\rm lit}^2-4/3)/2=3\omega+1$ at $n=2$, exactly Chapter 24. Here $\beta_{\rm lit}^2=\beta_{\rm book}^2/2$ for the book's standard longest-root squared length 2.

These specializations explain the existing acknowledgements at `part6-soliton-smatrices/23-cn-solitons.qmd:145` and `part6-soliton-smatrices/24-a2n-solitons.qmd:77`. For $n\ge3$ the two earlier Toda theories have the opposite dual assignments from the two under review.

## 2. The $c_n^{(1)}$ spectrum was predicted earlier

**Correct as a prior conjecture.** [N. J. MacKay, *Quantum affine Toda solitons*, §2.1, p. 10](https://arxiv.org/pdf/hep-th/9711148v2#page=10) gives the unnumbered line
$$
\frac{M_a}{M_n}=2\sin\frac{a\pi}{H'} .
$$
He starts with the particle ratios and explicitly invokes his [conjecture (3), p. 8](https://arxiv.org/pdf/hep-th/9711148v2#page=8). His primes on p. 10 distinguish $c_n$ from $b_n$. Use the imaginary-coupling value $\epsilon'=-\beta^2/(4\pi)$, $h=2n$ and $h^\vee=n+1$. In Chapter 23 notation,
$$
\lambda'=-1/\epsilon'-(n+1)/(2n),\qquad
2n\lambda'=2n\omega+n-1,\qquad \omega=4\pi/\beta^2-1 .
$$
The $c_n$ particle value of $H'$ continued to imaginary coupling is
$$
H'=2n-\frac{2\beta^2}{8\pi-\beta^2}
=\frac{2n\lambda'}{\omega+1/2},\qquad
\frac{n\pi}{H'}=\frac{\pi}{2}+\frac{\pi}{4n\lambda'} .
$$
For $a<n$ his relation gives $m_a=2M_a\sin(\pi/(4n\lambda'))$ and $m_n=2M_n\sin(\pi/(2n\lambda'))$. Hence
$$
\frac{M_a}{M_n}=2\cos\frac{\pi}{4n\lambda'}\,
\frac{\sin(a\pi/H')}{\sin(n\pi/H')}=2\sin\frac{a\pi}{H'} .
$$
This verifies both the denominator and its coupling convention. Credit the prediction separately from its derivation by fusion. The preprint appeared in 1997 and the journal paper in 1998.

The matrix part was also known. [Delius, Gould and Zhang (1996), (4.31)](https://arxiv.org/pdf/q-alg/9508012v2#page=15) give
$\rho_k(u)=\prod_{i=1}^{l-k}\langle\tfrac12(a-1)+i\rangle_{(-1)^i}$.
Taking $a=1,l=n$ with their deformation parameter $q_{\rm old}=q_{\rm VI}^{-2}$ gives the alternating pole positions $x=(-1)^{j+1}q_{\rm VI}^{-2j}$. With $x=e^{2\pi i t}$ these fix $t=j\omega+(j-1)/2$ only modulo integers. The choice of lifts affects the physical masses.

[Gandenberger, MacKay and Watts, end of §5](https://arxiv.org/pdf/hep-th/9509007v2#page=12) explicitly include $S_{nn}$ of $c_n^{(1)}$ among the cases for which “we expect to deal with these in a future paper.” Section 6 then treats $b_n^{(1)}$. This is evidence of a proposed programme. I found no follow-up giving a general $c_n^{(1)}$ scalar factor.

## 3. Deriving the $a_{2n-1}^{(2)}$ spinor phase from the lattice

### 3.1 Source, scope and notation

[Vernier, Jacobsen and Saleur, *The continuum limit of $a_{N-1}^{(2)}$ spin chains*, Nucl. Phys. B **911** (2016) 52–93](https://doi.org/10.1016/j.nuclphysb.2016.07.026) give the general equations in §3.2. Their [§3.7](https://arxiv.org/pdf/1601.01559#page=19) says “we are not aware of any systematic study of the S-matrices for imaginary $a_{2n-1}^{(2)}$” and singles out $a_3^{(2)}=d_3^{(2)}$ as the exception. In [§3.4, (58), (61)–(71)](https://arxiv.org/pdf/1601.01559#page=14) the last sea describes the spinor in their reversed labelling, with phase $F_{11}$ of Gandenberger and MacKay.

**Assumptions for the physical interpretation.** Work in regime I, $0<\gamma<\pi/2$, with $n\ge2$. Assume the VJS scaling identification and that the scattering of two holes in sea $n$ with no extra internal excitations gives the spinor highest-weight channel, as in their rank-two comparison. Chapter 24 normalizes $\check R$ to 1 on that channel, so this eigenamplitude is the scalar $F$. The calculation below proves an identity between the density kernel and the proposed scalar kernel independently of the physical assumptions. It does not determine the internal scattering from the lattice, and no continuation through regime II is needed.

Use $\nu$ for the Fourier frequency called $\omega$ in VJS, $\lambda$ for their real rapidity coordinate (or its difference), and $\theta$ for relativistic rapidity. Write $w$ for the book's $\omega$. With the longest root squared 4 in VJS and 2 in the book's standard convention,
$$
\beta_{\rm VJS}^2=4\gamma,\qquad \beta_{\rm book}^2=8\gamma,\qquad
w=\frac{\pi}{2\gamma}-1,\qquad T=(2n-1)w+n-1,\qquad t=\frac{T\theta}{i\pi}.
$$
The two deformation parameters are $q_{\rm lattice}=e^{i\gamma}$ and $q_{\rm VI}=e^{-i\pi^2/(2\gamma)}$. The comparison uses the coupling map, without identifying the two $q$'s. Define
$$
u=\gamma\nu,\quad g=u/2,\quad b=(w+1/2)u,\quad c=\pi\nu/4,\quad
d=b-c=c-g,\quad L=nb-c=Tu/2 .
$$
Here $c$ is an auxiliary variable unrelated to the sine prefactor $c(t)$ of Chapter 21.

### 3.2 A density index in VJS (37)

**Wrong as printed.** In [the preprint, p. 11](https://arxiv.org/pdf/1601.01559#page=11) and [the journal version, p. 62](https://inspirehep.net/files/a308db51ed5a23e757b47d719fad53f3#page=11), the last term of the $\rho_{n-1}$ equation in (37) reads
$$
+\frac{\sinh\frac{\omega\gamma}{2}}{\sinh\frac{\omega\pi}{4}}\rho_{n-1}.
$$
Replace the final $\rho_{n-1}$ by $\rho_n$. The printed version leaves $(I-K(0))_{n-1,n}=0$. Equation (38) requires $-2\gamma/\pi$, exactly the negative zero-frequency limit of this coefficient. The explicit rank-three [equation (87)](https://arxiv.org/pdf/1601.01559#page=18) uses $\rho_3$ in row two. At rank two use [equation (52)](https://arxiv.org/pdf/1601.01559#page=13) directly, since the first and penultimate rows coincide. This is a separate issue from (98) already in Appendix D.

### 3.3 Invert the bare equations

Set $r=\sinh g/\sinh(2c)$ and $s=\sinh g/\sinh c=2r\cosh c$. Let $e_1$ be the first coordinate vector. Before staggering, (37) is
$$
\rho+\rho^h=r e_1+K\rho,\qquad A=I-K,\qquad
\rho+\rho^h=A^{-1}r e_1+(I-A^{-1})\rho^h .
$$
Staggering modifies the source only. The diagonal entries of $A$ are
$$
A_{jj}=1-\frac{\sinh(2c-2g)}{\sinh(2c)}=2r\cosh b\quad(j<n),
\qquad A_{nn}=1-\frac{\sinh(c-2g)}{\sinh c}=2s\cosh d.
$$
Its symmetric off-diagonal entries $A_{j,j+1}$ are $-r$ for $j<n-1$ and $-s$ for $j=n-1$. All others vanish. The coefficient of $\rho_n^h$ in the last physical equation is $-D$, where $D=(A^{-1})_{nn}-1$.

For $0\le k<n$ let $\Delta_k$ denote the leading principal minor of size $k$, with $\Delta_0=1$. Expanding the tridiagonal determinant gives the following recurrence for $2\le k<n$ and its solution
$$
\Delta_1=2r\cosh b,\qquad
\Delta_k=2r\cosh b\,\Delta_{k-1}-r^2\Delta_{k-2},\qquad
\Delta_k=r^k\frac{\sinh((k+1)b)}{\sinh b}.
$$
The final step gives $\det A=2s\cosh d\,\Delta_{n-1}-s^2\Delta_{n-2}$. Using $d=b-c$,
$$
\cosh d\,\sinh(nb)-\cosh c\,\sinh((n-1)b)=\sinh b\,\cosh(nb-c).
$$
Consequently $\det A=2sr^{n-1}\cosh L$. The two relevant cofactors yield
$$
(A^{-1}r e_1)_n=\frac{r^{n-1}s}{\det A}=\frac{1}{2\cosh L},\qquad
\boxed{D(u)=\frac{\sinh c\,\sinh(nb)}{2\sinh g\,\sinh b\,\cosh L}-1}.
$$
At zero frequency take the continuous limit $D(0)=n\pi/(4\gamma)-1$. The source pole nearest the real axis is at $\nu=i\pi/(T\gamma)$, so the exponential scale in $\lambda$ gives $\theta=\pi\lambda/(T\gamma)$ and $tu=-i\nu\lambda$. For $n=3$, $L=\nu(5\pi/4-3\gamma/2)$, exactly the denominator in (90).

### 3.4 The sign and normalization of the phase

With VJS (25), $\hat f(\nu)=\int_{\mathbb R}e^{i\nu\lambda}f(\lambda)\,d\lambda/(2\pi)$. In the orientation of (58) and (61), the transform of $(1/i)\partial_\lambda\log F$ is $-D(\gamma\nu)$. Integrating the even kernel with $F(0)=1$ gives
$$
\log F_{\rm holes}(t)
=-2i\int_0^\infty\frac{d\nu}{\nu}\sin(\nu\lambda)D(\gamma\nu)
=2\int_0^\infty\frac{du}{u}\sinh(tu)D(u).
$$
At $n=2$, expand $\sinh(2b)$ and use $L=2b-c$. The subtraction gives
$$
D(u)=\frac{\sinh(wu/2)\cosh(wu)}{\sinh(u/2)\cosh((3w+1)u/2)} .
$$
This is the integrand factor in VJS (61) with $\mu_{\rm GK}=t$ and their integration variable equal to $u$. Their integral runs over both signs of the frequency, accounting for the 2. Reversing the sign would invert the amplitude. The logarithmic derivative alone leaves the constant sign free.

### 3.5 Recover the same kernel from the Gamma product

**Correct identity for the proposed scalar.** Use `part6-soliton-smatrices/21-construction.qmd:40–52` with the lifts from `24-a2n-solitons.qmd:29–35`,
$$
a_j=(2j-1)w+j-1,\qquad a_n=T.
$$
The cutoff matters. The following argument keeps the terminal Gamma factors until the last step. Take $t$ imaginary and use logarithms continuous from $t=0$ after removing the constant sign. For one lift $a$ put
$$
H_a(z)=\Gamma(z-a)\Gamma(1+z+a),\qquad
G(z)=\log\Gamma(z+t)-\log\Gamma(z-t),\qquad
P_k=G(kT-a)+G(kT+1+a).
$$
At cutoff $M$ in Chapter 21, each lift contributes, up to $t$-independent constants,
$$
F_{a,M}(t)=\sin\pi(t-a)
\prod_{m=1}^{M}
\frac{H_a(t+(2m-2)T)H_a(-t+(2m-1)T)}
     {H_a(t+(2m-1)T)H_a(-t+2mT)} .
$$
Take the odd part $\tfrac12\log[F_{a,M}(t)/F_{a,M}(-t)]$. This removes the normalization constants. For the full scalar the limit of the odd part is $\log F(t)$ by braiding unitarity and $F(0)=1$. Reflection gives
$$
\sin\pi(t-a) H_a(t)=\pi\frac{\Gamma(1+a+t)}{\Gamma(1+a-t)} .
$$
Every internal shifted pair now contributes with alternating sign. The final denominator appears only once. With $N=2M$ the odd part is
$$
G(1+a)+\sum_{k=1}^{N-1}(-1)^k P_k+\tfrac12 P_N .
$$
For $a=T$, the $k=1$ term contains $-G(0)$. Since $\Gamma(t)/\Gamma(-t)=-\Gamma(1+t)/\Gamma(1-t)$, replace $G(0)$ by $G(1)$ after fixing the sign. This is the only zero argument for $w>0$.

For $z>0$ use the log-Gamma integral
$$
G(z)=2\int_0^\infty\frac{du}{u}
\left(t e^{-u}-\frac{e^{-zu}\sinh(tu)}{1-e^{-u}}\right).
$$
The coefficients of $t e^{-u}$ sum to $1+2\sum_{k=1}^{N-1}(-1)^k+1=0$. To track the coefficient of $-2\sinh(tu)/u$, set $p=e^{-Tu}$. Before shifting the endpoint, its numerator over $1-e^{-u}$ is
$$
E_N=e^{-(1+a)u}+
(e^{au}+e^{-(1+a)u})\left(\sum_{k=1}^{N-1}(-p)^k+\tfrac12p^N\right).
$$
The parenthesis equals $-p/(1+p)-p^N(1-p)/(2(1+p))$. Thus
$$
\frac{E_\infty}{1-e^{-u}}=
\frac{e^{-(1+a)u}-e^{-(T-a)u}}{(1+e^{-Tu})(1-e^{-u})}
=-\frac{\sinh((a+1/2-T/2)u)}{2\sinh g\,\cosh L}.
$$
For the cutoff error, $(1-p)/(1-e^{-u})$ stays bounded at zero and $|\sinh(tu)/u|$ is bounded on the integration ray. The remaining exponential is bounded by a constant times $e^{-(NT-a)u}$. Its integral tends to zero. For $a=T$ make the endpoint adjustment **before** integrating. The replacement of $-1$ by $-e^{-u}$ in $E_N$ adds 1 to $E_N/(1-e^{-u})$, giving a single **minus one** in the positive-sign kernel. It cancels the constant large-$u$ tail. Dropping either the last half-weight or this endpoint term can spoil the comparison.

Since $(a_j+1/2)u=(2j-1)b$, summing the lifts gives
$$
\log F(t)=2\int_0^\infty\frac{du}{u}\sinh(tu)
\left[\frac{\sum_{j=1}^n\sinh((2j-1)b-L)}{2\sinh g\,\cosh L}-1\right].
$$
Sum the geometric progressions in the two exponentials of the hyperbolic sine,
$$
\sum_{j=1}^n\sinh((2j-1)b-L)
=\frac{\sinh(nb)\sinh(nb-L)}{\sinh b}
=\frac{\sinh(nb)\sinh c}{\sinh b}.
$$
The bracket is exactly $D(u)$ of §3.3. Hence the logarithmic derivatives agree on real rapidity, and the phases agree in the common normalization. This is a calculation for the spinor highest-weight channel. Additional evidence is needed to infer that the lattice realizes the full non-diagonal S-matrix.

The ratios of the other channels are separately available from [Delius, Gould and Zhang (1994), (4.21)–(4.25)](https://arxiv.org/pdf/hep-th/9405030#page=13). At $n=3$ their (4.23)–(4.24) give factors $1,\langle1\rangle,\langle3\rangle,\langle1\rangle\langle5\rangle$ in descending exterior degree. With $q_{\rm old}=q_{\rm VI}^{-2}$ these give exponents $2,6,10$ in Chapter 24. Their general discussion after (2.10) says “the solution is uniquely determined up to the scalar factor $g_q(x)$.” Combining those eigenvalue ratios with the lattice result requires the charge-algebra and channel identifications above.

### 3.6 Independent numerical check

The scratch script `referee_scratch/smatrix_prior_20261214/check_phase.py` imports no book code. It builds $K$ from the bare equations and inverts $I-K$ numerically. It compares the result first to the unsummed lift kernel, then compares $2\int_0^\infty\cos(yu)D(u)\,du$ to the derivative of the original sine and Gamma product at $t=iy$. The latter uses the digamma function directly, without reflection or the integral conversion. The coupling samples are $w=\sqrt 2,e/2,1/\sqrt3$, with $u=0.01,0.2,0.6,1,2,4$ for each. The derivative comparison uses $w=\sqrt2$, $y=0.31T/\pi$, integration to $u=38$ and extrapolation in inverse product cutoff from $M=512,1024,2048,4096$.

| $n$ | Maximum kernel difference, 18 tests | Lattice $d\log F/dt$ | Absolute difference from product | Output |
|---|---:|---:|---:|---|
| 2 | 6.66e-16 | 2.227664912394 | 4.87e-13 | PASS |
| 3 | 4.00e-15 | 2.370659897264 | 8.60e-13 | PASS |
| 4 | 9.77e-15 | 2.352559746341 | 4.26e-12 | PASS |
| 5 | 2.04e-14 | 2.329331358615 | 1.98e-12 | PASS |
| 8 | 1.19e-13 | 2.320817232834 | 6.47e-13 | PASS |

These are observed absolute differences. The numerical cutoffs do not provide rigorous error bounds. The all-rank dependence comes from the calculation in §§3.3–3.5.

## 4. The exceptional pair

### 4.1 The $\mathbf{26}$ of $e_6^{(2)}$

[Delius, Gould and Zhang (1994), §4.6, (4.63)–(4.64)](https://arxiv.org/pdf/hep-th/9405030#page=21) use the untwisted $U_q(f_4^{(1)})$. Their Casimir line reads
$$
C(\lambda_1)=36,\quad C(2\lambda_4)=52,\quad C(\lambda_3)=48,\quad C(\lambda_4)=24 .
$$
The successive half-differences on the graph $0,\lambda_1,2\lambda_4,\lambda_3,\lambda_4$ are $-18,-8,2,12$. Divide (4.64) by the coefficient $\langle-18\rangle\langle-8\rangle$ of $2\lambda_4$ and use $\langle-r\rangle\langle r\rangle=1$. In the channel order $324,273,52,26,1$ the answer is
$$
1,\quad\langle2\rangle,\quad\langle8\rangle,\quad
\langle2\rangle\langle12\rangle,\quad\langle8\rangle\langle18\rangle .
$$
**Correct** as credited at `part6-soliton-smatrices/25-e6-solitons.qmd:70`. For example, $t=4\omega$ and $4\omega+1$ have the same $x=q^{-8}$ and distinct rapidities. The physical lift is additional information.

[Corrigan, Dorey and Sasaki (1993), §1](https://arxiv.org/pdf/hep-th/9304065#page=2) say “The discussion in this article will be restricted to the real-coupling theories.” Their §4 treats the particle amplitudes for the exceptional pair. It supplies a comparison for the breather sector.

### 4.2 The $\mathbf{27}$ of $f_4^{(1)}$

**Wrong graph label in the preprint. Correct pole ranks after that repair.** [Gandenberger, MacKay and Watts, arXiv v2, §4.4, printed p. 8](https://arxiv.org/pdf/hep-th/9509007v2#page=9) use the alternative horizontal $C_4$. The top row reads
$$
V_{2\lambda_2}\xrightarrow{1}V_{\lambda_1+\lambda_2}\xrightarrow{4}V_2 .
$$
Read the middle weight as $\lambda_1+\lambda_3$. I checked the preprint image. I have not established whether the journal printing retains the error.

For $C_4$ take $\lambda_j=e_1+\dots+e_j$ in orthogonal coordinates. Every weight of the square of $V_{\lambda_2}$ has even coordinate sum since roots have even sum. The printed weight has odd sum. Independently, let $\rho=(4,3,2,1)$ and $z=\lambda+\rho$. The Weyl dimension and Casimir in long-root squared length 2 are
$$
\dim V_\lambda=\prod_i\frac{z_i}{\rho_i}
\prod_{i<j}\frac{z_i^2-z_j^2}{\rho_i^2-\rho_j^2},
\qquad C(\lambda)=\frac{z^2-\rho^2}{2}.
$$
The exact output of `referee_scratch/smatrix_prior_20261214/check_c4.py` is summarized below.

| Weight | Dimension | $C$ |
|---|---:|---:|
| $2\lambda_2$ | 308 | 18 |
| $\lambda_1+\lambda_2$ (printed middle) | 160 | $27/2$ |
| $\lambda_1+\lambda_3$ (replacement) | 315 | 16 |
| $\lambda_2$ | 27 | 8 |
| $\lambda_4$ | 42 | 12 |
| $2\lambda_1$ | 36 | 10 |
| $0$ | 1 | 0 |

The total changes from 574 to $729=27^2$. For the top two edges, the two arrows down to row two, the horizontal edge there and the last downward edge, the half-differences change from $(9/4,11/4,3,7/4,1,6)$ to $(1,4,3,3,1,6)$. Only the latter reproduce the graph.

Use their (3.6), (3.10), index 2 in Table 1, and the alternating column parities of §4.4. In the book's inverse-$q$ convention, a horizontal arrow labelled $j$ contributes a pole at $q^{-2j}$ and a vertical one at $-q^{-2j}$. Normalize the top left channel to 1. For generic $q$ the channels containing each factor give the ranks below.

| Pole | Channel dimensions carrying the pole | Rank |
|---|---|---:|
| $q^{-2}$ | $315+27+36$ | 378 |
| $q^{-8}$ | $27$ | 27 |
| $-q^{-6}$ | $42+36+1$ | 79 |
| $-q^{-12}$ | $1$ | 1 |

Output was `PASS pole ranks 378 27 79 1`. This verifies the pole positions and ranks in `part6-soliton-smatrices/26-f4-solitons.qmd:17–20`. A comparison of ranks alone does not prove entrywise equivalence of the two presentations. Equation (5.1) of the old paper keeps $S^{(0)}$ as a scalar prefactor, and §6 calculates it for $b_n^{(1)}$. I found no $f_4^{(1)}$ scalar there. I did not re-referee the one-loop or CDD obstruction.

## 5. Search coverage and limits

I searched the web and arXiv under the physical and dual algebra names, including spinors, twisted R-matrices, imaginary and complex Toda theory, soliton and kink scattering, staggered chains and restricted models. I also searched INSPIRE titles, abstracts and author records, including Delius, MacKay and Gandenberger. Citation searches on the principal R-matrix, scattering, review and lattice papers returned 115 distinct INSPIRE records after deduplication by record ID. That is a screening count, not a count of full texts read. The four result sets in the scratch directory are `citesgmw.json`, `vjsref.json`, `otherref.json` and `dgzref.json`.

Two scope limits matter.

* [Kneipp, §5 and conclusions](https://arxiv.org/pdf/hep-th/9909128v2) obtains “the semiclassical limit for the transmission amplitude of the two soliton S-matrix”. This is relevant prior scattering work for the untwisted theories. It leaves the generic quantum scalar undetermined.
* [MacKay, reference 2](https://arxiv.org/pdf/hep-th/9711148v2#page=14) lists G. M. Gandenberger, *Exact S-matrices for quantum affine Toda solitons and their bound states*, Cambridge PhD thesis (1996). I did not locate a readable full text of that thesis. An unqualified first-in-the-literature claim would go beyond this search.

## 6. Proposed edits for Claude

All paths beginning with `2` in this section are relative to `part6-soliton-smatrices/`. Keep the present status labels. The priority changes concern the provenance and scope of the claims.

1. **`appendices/E-original-results.qmd:21`.** Keep the heading and replace its general negative with the following.

   > We have found no earlier explicit soliton S-matrix including the physical scalar factor for the spinors of $c_n^{(1)}$ and $a_{2n-1}^{(2)}$ with $n\ge3$, or for the $\mathbf{26}$ of $e_6^{(2)}$. The rank-two cases were known [@gmw1996; @gm1995]. The $\mathbf{27}$ R-matrix of the charge algebra of $f_4^{(1)}$ was known [@gmw1996]. Its physical soliton S-matrix remains open.

   At lines 23–24 credit MacKay for the mass prediction and VJS for the lattice equations. Preserve the distinction between the spinor amplitude and the six amplitudes for $c_3^{(1)}$. If the calculation in §3 is incorporated, a suitable ending for line 24 is “The masses agree with one loop. With the spinor channel identified as in @sec-a2n-lattice, the lattice equations of Vernier, Jacobsen and Saleur also reproduce the logarithmic derivative of the spinor scalar factor (@sec-sm-a2n).”

2. **`22-known-smatrices.qmd:30,78,89`.** Add $n\ge3$ to the $a_{2n-1}^{(2)}$ row and mention $a_3^{(2)}\simeq d_3^{(2)}$ in the earlier $d_{n+1}^{(2)}$ row at line 21. Replace the abstract's first two sentences at line 78 with “We propose spinor-soliton S-matrices for $c_n^{(1)}$ and $a_{2n-1}^{(2)}$ with $n\ge3$ and a soliton S-matrix for the $\mathbf{26}$ of $e_6^{(2)}$. We examine a candidate for the $\mathbf{27}$ of $f_4^{(1)}$.” At line 89 replace “It had not been done …” with “The two rank-two cases already occur in this list. For the higher-rank spinors and the exceptional pair we found no earlier explicit physical scalar factors for the multiplets considered here.” The current attribution of the R-matrices can stay.

3. **`23-cn-solitons.qmd:48,145`.** After the mass formula add “MacKay [@mackay1998, Sec. 2.1] predicted the same soliton mass ratios from the particle masses and a conjectured relation between a particle and its parent soliton. Here the ratios follow from the spinor fusion poles.” In the Notes replace the assertion of novelty with “Gandenberger, MacKay and Watts [@gmw1996, Sec. 5] singled out $S_{nn}$ for future work. We give its scalar factor for $n\ge3$ and obtain all six amplitudes for $c_3^{(1)}$.” If discussing the earlier semiclassical limit, cite [@kneipp2000, Sec. 5].

4. **`24-a2n-solitons.qmd:55–63,77`.** Add the regime-I derivation of §3 after the mass comparison. Retain the assumption identifying the hole channel, the Fourier sign check at $n=2$, the endpoint subtraction and the distinction between the two $q$'s. A suitable replacement for the historical claim in line 63 and the closing sentence at line 77 is “Vernier, Jacobsen and Saleur [@vernier2016, Secs. 3.4 and 3.7] compared the scattering phases at rank two. We extend the scalar comparison to general rank and combine it with the spinor R-matrix of Delius, Gould and Zhang [@dgz1994].” Use this wording only if the derivation is integrated. Otherwise say simply that VJS gave the general density equations and worked out the scattering comparison at rank two.

5. **`25-e6-solitons.qmd:70`.** Keep the existing credit. If the scope needs clarifying, add “The physical lifts of the poles and the scalar factor enter separately in @sec-fixing-zeros-mass-pattern.”

6. **`26-f4-solitons.qmd:13,189`.** After independent verification, replace “we have not compared the two pole by pole” with “The earlier tensor-product graph gives the same four pole positions and residue ranks after the node correction described in the Notes.” Include the dimension and Casimir check in the Notes. Limit the correction to the arXiv version unless the journal version is checked.

7. **`appendices/D-corrections.qmd:160–162` and the Notes of Chapters 24 and 26.** Recheck each original line and reproduce the calculation with book code before recording a correction. For VJS add “In (37) the final density in row $n-1$ is printed as $\rho_{n-1}$. Equations (38), (52) and (87) require $\rho_n$.” Keep the separate entry for (98). For Gandenberger, MacKay and Watts add a separate entry “In the graph in §4.4 of arXiv:hep-th/9509007v2 the middle node of the top row reads $V_{\lambda_1+\lambda_2}$. The dimensions and the Casimir differences require $V_{\lambda_1+\lambda_3}$.” If added, keep the original-results list in sync. These are proposed misprint corrections.

8. **`references.bib`.** The two keys below are absent at the reviewed commit. The metadata come from [MacKay's INSPIRE entry](https://inspirehep.net/literature/451297) and [Kneipp's INSPIRE record](https://inspirehep.net/api/arxiv/hep-th/9909128). Add the second if cited.

```bibtex
@article{mackay1998,
  author = {MacKay, N. J.},
  title = {Quantum affine {Toda} solitons},
  journal = {Rev. Math. Phys.}, volume = {10}, pages = {1111}, year = {1998},
  eprint = {hep-th/9711148}, archivePrefix = {arXiv}, note = {arXiv:hep-th/9711148},
  doi = {10.1142/S0129055X98000367}
}
@article{kneipp2000,
  author = {Kneipp, Marco A. C.},
  title = {Vertex operators, semiclassical limit for soliton {S}-matrices and the
           number of bound states in affine {Toda} field theories},
  journal = {Nucl. Phys. B}, volume = {577}, pages = {390--404}, year = {2000},
  eprint = {hep-th/9909128}, archivePrefix = {arXiv}, note = {arXiv:hep-th/9909128},
  doi = {10.1016/S0550-3213(00)00104-8}
}
```

## 7. Reproduction and integration checks

From the repository root the independent scratch checks are

```bash
python3 referee_scratch/smatrix_prior_20261214/check_phase.py
python3 referee_scratch/smatrix_prior_20261214/check_c4.py
```

The first uses NumPy and SciPy. The second uses only the standard library. The evidence needed to reimplement both is above because the scratch directory is local. For integration, derive the comparison afresh from VJS (37), (52) and (87) and the scalar product in `@sec-scalar-factor`. A book check should compare against the original Gamma product, include rank two and the explicit rank-three equations, and check the zero-frequency limit. For the exceptional graph, check the weights and arrow labels as well as the four ranks. Index any new scripts in the relevant README and cite them at the claims. The book should cite the original papers and its own checks.

## Integration

Reserved for Claude's record of independent verification, changes and rejected items.

Integrated by Claude (Opus 5.5) on 17 December 2026, on branch `claude/smatrix-prior-art` from `main` at `3458201`. Since the reviewed commit the Part VI chapters were renumbered by one (the report's chapters 21–26 are now 22–27), and chapter 27 gained a lifted $\mathbf{27}$ amplitude for $f_4^{(1)}$ (PR #80). The referee's scripts are in `briefs/soliton_smatrix_prior_art_report_scripts/`; rerun there, they reproduce the outputs quoted in §§3.6 and 4.2 exactly.

| Item | Verdict | How it was checked | Files changed |
|---|---|---|---|
| §1 rank-two exceptions $c_2^{(1)}\simeq b_2^{(1)}$, $a_3^{(2)}\simeq d_3^{(2)}$ | **Verified** | Read GMW §6 (6.1)–(6.3) and GM §3 (pdftotext of the arXiv PDFs). $n\lambda=2\omega+\tfrac12$ is the book's $T$ for $c_2^{(1)}$, and $3\lambda_{\rm GK}/2=3\omega+1$ is its $T$ for $a_3^{(2)}$. The affine diagram of $b_2^{(1)}$ was recomputed by hand: $\alpha_0$ joins the short root with $a_{02}=-2$, which gives the diagram of $c_2^{(1)}$. The chapters already credited both cases; only the general claims overstated. | `E-original-results.qmd`, `23-known-smatrices.qmd` (table, abstract, introduction), `45-twelve-gaps.qmd` (H10) |
| §2 MacKay's mass prediction | **Verified** | Read MacKay p. 10: for $c_n$ it derives $M_a/M_n=2\sin(a\pi/H')$ from conjecture (3), with $H'$ the DGZ particle value, which is the book's $H$. | `24-cn-solitons.qmd` (after the mass formula; Notes), Appendix E item |
| §2 GMW "future paper" | **Verified** | Quoted line at the end of GMW §5 lists $S_{nn}$ in $c_n^{(1)}$ (and $a_{2n}^{(2)}$). | `24-cn-solitons.qmd` Notes, `23-known-smatrices.qmd` |
| §3.2 VJS (37) misprint | **Verified** | Read (37), (38), (52), (87) in the arXiv text, and (37) in the journal PDF: the last term of row $n-1$ is printed $\rho_{n-1}$ in both. The book's `code/vernier/bethe_masses.py` already used $\rho_n$. | Appendix D (VJS entry), `25-a2n-solitons.qmd` (text and Notes) |
| §§3.3–3.5 all-rank identity of the lattice kernel and the scalar factor | **Verified, modified** | New book script `code/vernier/lattice_phase.py`, written from VJS (37) and `sec-scalar-factor`, not from the referee's script. It inverts $1-K$ in mpmath and checks the closed form of $D$ and of the source ($n=2,3,4,5,8$, four generic $\omega$, six $u$, to $10^{-24}$), $D(0)$, the agreement with VJS (58) and (61) at $n=2$, and $d\log F/dt$ at $t=iy$ from digamma functions of the Gamma product against $2\int\cos(yu)D\,du$, to $10^{-24}$. Stated as `prp-a2n-lattice-phase` **[Proposition, sketch]**, with the proof in outline. The two physical assumptions (the scaling identification, and the highest-weight channel for holes of sea $n$) are stated separately in the text, not inside the label. Variables were renamed to avoid clashes with the chapter ($\kappa$ for the report's $c$, $\sigma$ for the densities, because $\rho_k$ are the R-matrix eigenvalues there). | `25-a2n-solitons.qmd` (new `sec-a2n-lattice-phase`), Appendix E (new item), `code/README.md` |
| §3.5 the other channels from DGZ (1994) | **Verified** (already in the book) | The chapter already cites DGZ (4.21)–(4.25) for $\rho_k$. Only a sentence on what the lattice does not give was added. | `25-a2n-solitons.qmd` |
| §4.1 $\mathbf{26}$ eigenvalues of $e_6^{(2)}$ | **Verified**; no edit | Divided DGZ (4.64) by $\langle-18\rangle\langle-8\rangle$ by hand: $1,\langle2\rangle,\langle8\rangle,\langle2\rangle\langle12\rangle,\langle8\rangle\langle18\rangle$ on $324,273,52,26,1$, which is the table of chapter 26. The existing credit is correct. The optional sentence (edit 5) was not added. | — |
| §4.2 GMW §4.4 graph node and pole ranks | **Verified** | New book script `code/rmatrix/smatrix/f4_gmw_graph.py`, standard library only. It decomposes $V_{\lambda_2}^{\otimes2}$ of $C_4$ by the Klimyk formula from the 27 weights, which is a stronger check than dimensions alone. Only $V_{\lambda_1+\lambda_3}$ occurs, the dimensions total 729, and the Casimir half-differences give $1,4,3,3,1,6$. The ranks are 378, 27, 79, 1. Read the printed graph myself. The rank agreement does not prove entrywise equivalence, and the text says so. Journal printing not checked; the text says "arXiv version". | `27-f4-solitons.qmd` (§ R-matrix, Notes), `code/rmatrix/README.md`; Appendix D entry added and then removed (see the addendum) |
| §5 Kneipp | **Verified**, not cited | His semiclassical transmission amplitude is for any ATFT. It is not a quantum scalar factor and is not needed for a priority claim, so `kneipp2000` was not added. | — |
| §5 Gandenberger's thesis | **Not checked** (unavailable) | All new priority statements say "we found no earlier …" rather than claiming absolute priority. | — |
| §6 edit 1, f4 wording | **Modified** | "Its physical soliton S-matrix remains open" is superseded by PR #80. The $\mathbf{27}$ is now listed among the multiplets for which we found no earlier scalar factor. | Appendix E |
| §6 edit 8, bibliography | **Modified** | `mackay1997` already held hep-th/9711148, so the duplicate key `mackay1998` was not added. The existing entry became an `@article` with the journal data (Rev. Math. Phys. 10 (1998) 1111–1123). These were confirmed from INSPIRE and from the Crossref record of DOI 10.1142/S0129055X98000367. | `references.bib` |

No status label was upgraded. The one new label is **[Proposition, sketch]** on `prp-a2n-lattice-phase`. It has a proof outline in the text, the referee's independent derivation and a high-precision numerical check. A referee pass on the sketch itself would still be useful before calling it a Theorem.

**Addendum, same day.** The editor supplied the journal version of GMW (Nucl. Phys. B 465 (1996) 329–349). On p. 337 its graph has the correct node $V_{\lambda_1+\lambda_3}$, so the misprint is only in arXiv v2. The `gmw1996` entry in Appendix D was removed. Chapter 27 now records the arXiv misprint in one clause of its Notes, and the script's docstring was updated to match.

**Addendum: Gandenberger's thesis (searched 17 December 2026).** Gandenberger, *Exact S-matrices for quantum affine Toda solitons and their bound states*, PhD thesis, Cambridge 1996, is cited as "unpublished". It was "available as postscript file" from the DAMTP HEP pages (hep-th/9806003, ref. [12]; hep-th/9703158, ref. [5]). The Wayback Machine has the 1999 DAMTP publications page, which links `theses/GMGThesis.ps.gz` and `theses/GMGSummary.ps`, but no capture of either file. The live DAMTP site was unreachable from here. INSPIRE has no record of the thesis, and web searches found no repository copy. The thesis therefore remains unread. There is strong indirect evidence that it contains no $c_n^{(1)}$ soliton S-matrix:
- in November 1997, after the thesis, MacKay (hep-th/9711148, p. 9) calls $b_n$ "the only case in which the S-matrices have been calculated and thoroughly examined";
- on p. 10 he predicts the $c_n$ soliton masses from his conjecture, rather than citing an S-matrix.

Gandenberger's own later papers (hep-th/9703158, hep-th/9806003) cite the thesis only for $a_2^{(1)}$, $d_{n+1}^{(2)}$ and $b_n^{(1)}$ material. The book's wording, "we found no earlier …", stands. A copy could come from Cambridge University Library, from Gandenberger, or from MacKay.

Checks: `python3 check-refs.py` passes. `code/vernier/lattice_phase.py` prints PASS on all 16 checks (about 90 s). `code/rmatrix/smatrix/f4_gmw_graph.py` prints PASS on all 6.
