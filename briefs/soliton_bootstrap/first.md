# The first breathers of the $f_4^{(1)}$ solitons

> For the work after this report see [second singlets](second-checks.md) and [fifth-order poles](quintic.md). The proposed editorial changes have not been made in the book.

15 December 2026 · Codex (GPT-6)

Independent check of [REVIEW §5](interim.md). I used the book, the [proposed scalar](breathers.md), the [charged fusion prescription](fusion.md) and the primary CDS formulas as inputs. The computations here use no book or earlier referee code. I inspected the search code and its saved output for the diagnosis in §6.

**Verdict.** The main result is correct for the proposed amplitudes. The tree-level test selects the gradation coupling. The $j=0$ scalar passes the first-breather and one-loop mass tests. The exclusion of the whole $\mathbf{27}$ family in chapters 20 and 27 is wrong. The physical S-matrix identification remains a **[Conjecture]**. I found a further search defect and a discrepancy between the chapter and its archived run.

## 1. The tree term determines the coupling

Use $g=i\beta$, $\beta>0$, longest root squared 2 and Lagrangian mass parameter 1. Write $w=\omega$. For the tree test leave $w$ independent of $\beta$. Set $T=6w+3/2$, $t=T\theta/(i\pi)$ and $X=\cosh\theta$. The input lifts are
$$
 A=\{w,3w+1/2,4w+1,T\}.
$$

**Correct.** Starting with chapters 9 and 12, take the five roots
$$
 -e_1-e_2,\quad e_2-e_3,\quad e_3-e_4,\quad e_4,\quad (e_1-e_2-e_3-e_4)/2 .
$$
The positive dependence with affine coefficient 1 gives marks $(1,2,3,4,2)$. The eigenvalues of $\sum_j n_j\alpha_j\alpha_j^{\mathsf T}$ in increasing order are
$$
 (3-\sqrt3,\ 6-2\sqrt3,\ 3+\sqrt3,\ 6+2\sqrt3).
$$
For unit eigenvectors $v_a$ define $c_{a_1\ldots a_r}=\sum_j n_j\prod_l(\alpha_j\cdot v_{a_l})$. Thus $C_{a_1\ldots a_r}=g^{r-2}c_{a_1\ldots a_r}$. Direct contraction gives
$$
 c_{2222}=7-\frac{10\sqrt3}{3},\qquad
 (c_{22k}^2)_{k=1}^4=(0,12-6\sqrt3,0,4-2\sqrt3).
$$
At imaginary coupling the contact graph and three exchanges give $S_{22}=1+i\beta^2 A_{22}(X)/\sinh\theta+O(\beta^4)$ with
$$
\begin{aligned}
 4m_2^2 A_{22}
 &=c_{2222}+\sum_k c_{22k}^2
 \left[\frac{1}{2m_2^2(1+X)-m_k^2}-\frac1{m_k^2}
 +\frac{1}{2m_2^2(1-X)-m_k^2}\right],\\
 A_{22}
 &=\frac{3-\sqrt3}{24}
 \frac{16X^4-20X^2+7+\sqrt3}{(4X^2-1)(4X^2-3)}.
\end{aligned}
$$

On the soliton side define $(y)=\sin[\pi(t+y)/(2T)]/\sin[\pi(t-y)/(2T)]$, $P(y)=(y)(T-y)$. Section 2 derives $S_{BB}=\prod_{y\in A}P(y)/P(y+1)$. Differentiate the elementary log block at fixed $\theta$ with respect to $y/T$. The derivative is $i\pi\sinh\theta/(X-\cos(\pi y/T))$. The reflected block contributes with the opposite derivative. Thus
$$
 S_{BB}=1+\frac{i\pi}{w\sinh\theta}D(X)+O(w^{-2}),\qquad
 D(X)=-\frac{X^2-1}{6}\sum_{k=1,3,4,6}
 \frac{2\cos(k\pi/6)}{X^2-\cos^2(k\pi/6)}.
$$
Reduction gives **$D=4A_{22}=8A_{11}$** identically. Consequently
$$
 \boxed{\frac1w=\frac{\beta^2}{4\pi}+O(\beta^4)}
$$
for particle 2. Particle 1 gives precisely the chapter's $1/(8\pi)$ coefficient. Moving the lifts by bounded constants leaves $D$ unchanged. The tree test alone cannot choose the lifts. The species assignment has an independent classical mass check in §3.

[Tree calculation](../soliton_bootstrap_scripts/first/tree.py) · [calculation](../soliton_bootstrap_scripts/first/tree.py) · [all ten tree terms](../soliton_bootstrap_scripts/first/perturbation.py). For the last check I differentiated the expanded CDS products at $B=0$ and compared each with the Lagrangian, including the distinct-particle $t$-channel product $-c_{iik}c_{jjk}/m_k^2$. All ten differences vanish over $\mathbb Q(\sqrt2,\sqrt3)(X)$.

## 2. Direct reduction of the $\mathbf{27}$ amplitude

**Correct, given the singlet bootstrap.** Compare an annihilating pair at separation $T$ with the singlet at $T-1$. Translating the upper argument by 1 leaves $x=e^{2\pi i t}$ unchanged. Crossing and unitarity cancel the matrices on the annihilation line. With $F$ the normalized scalar of chapter 22 and $d=(T-1)/2$ this gives $K(t)=F(t+d)/F(t+d+1)$ for a vector spectator. Therefore
$$
 S_{BB}(t)=K(t-d)K(t+d)
 =\frac{F(t)F(t+T-1)}{F(t+1)F(t+T)}
 =\frac{F(t)^2}{F(t+1)F(t-1)}.
$$
The last step uses the unit periodicity of $F(t+T)F(t)=c(t+T)/c(-t)$, from chapter 22. The normalizing constants and all sine prefactors cancel in the second difference. For one seed $\Gamma(t-y)\Gamma(1+t+y)$ the recurrence gives
$$
 r_y(t)=\frac{(t-y-1)(t+y)}{(t-y)(t+y+1)},\qquad r_y(-t)=1/r_y(t).
$$
The product of the $r_y$ on the even translates by $T$ divided by that on the odd translates runs over both directions. Since $r_y(t)=1+O(t^{-2})$ the paired product is unambiguous. Euler's sine product gives $P(y)/P(y+1)$ including its sign. In particular $P(T)=-1$.

I used [Corrigan, Dorey and Sasaki, pp. 7–9](https://arxiv.org/pdf/hep-th/9304065#page=9), (3.9), (4.5) and the **first** display on p. 9. Its particle-2 line reads
$$
 S_{22}(\Theta)=[1]_0\,[H/3-3]_0\,[H/3+1]_0\,[H/3+3]_0 .
$$
Write $H_b=2T/(w+1/2)$ and $H_s=2T/w$. At $H=H_b$ one has $l=T/H=w/2+1/4$ and $lB=-1/2$, $B=(H-12)/3$. Expand each $[x]_0$ into the numerator pair $P(l(x\pm1))$ and denominator factors $P(l(x-1)-1/2)P(l(x+1)+1/2)$. Cancel inverse blocks and use $P(T-y)=P(y)$. The surviving product is
$$
 S_{22}^{\rm CDS}(H_b)=
 -P(1)\frac{P(w)P(3w+1/2)P(4w+1)}
 {P(w+1)P(3w+3/2)P(4w+2)}
 =S_{BB}.
$$
This compares the full meromorphic functions. The parameter lies below the [CDS interval on p. 8](https://arxiv.org/pdf/hep-th/9304065#page=8). Their coupling caveat reads “it is not intended in this article to relate B explicitly to the coupling constant.” The continuation and the coupling test are separate steps.

As a numerical control I evaluated the chapter-22 product directly, dividing by its value at zero and fixing $F(0)=-1$. The code sums the Bernoulli-polynomial tail with Hurwitz zeta and compares two cutoff/order choices. At $w=\sqrt2,e,\sqrt{17}$ the largest relative error of the four-$F$ quotient against the block reduction was $8.4\times10^{-22}$ or less. [Code](../soliton_bootstrap_scripts/first/gamma_check.py) · [script](../soliton_bootstrap_scripts/first/gamma_check.py).

## 3. Which masses go together

**Correct.** Use the following charged fusions and spectral periods. Write $b=3w+1/2$, $c=w+1/2$. The half-angle for a fusion at $p$ is $\pi p/(2T)$.

| Parent | Construction | $s_i$ | CDS mass index for soliton at $H_s$ | CDS mass index for first breather at $H_b$ |
|---|---|---|---|---|
| $V=\mathbf{27}$ | input | $1$ | 1 | 2 |
| $U=\mathbf{79}$ | $VV$ at $b$ | $1/2$ | 2 | 1 |
| $Y=\mathbf{378}$ | $VV$ at $w$ | $1$ | 3 | 4 |
| $Z=\mathbf{3732}$ | $UU$ at $c$ | $1/2$ | 4 | 3 |

Put $u=\pi/H_b$, $v=\pi/H_s$. Then $u+v=\pi/6$ and $u-v=\pi/(4T)$. In units of $M_V$ the four soliton masses in the table are
$$
 1,\quad 2\cos(\pi/6+v),\quad 2\cos v,\quad 4\cos(\pi/6+v)\cos u .
$$
The singlet masses are $m_{B_i}=2M_i\sin(\pi s_i/(2T))$. In the particle order $(B_U,B_V,B_Z,B_Y)$,
$$
 \frac{m_2}{m_1}=\frac{\cos(u-v)}{\cos(\pi/6+v)}
 =2\cos(\pi/6+u),\quad
 \frac{m_3}{m_1}=2\cos u,\quad
 \frac{m_4}{m_2}=2\cos v .
$$
These are exactly [CDS (4.1)–(4.2)](https://arxiv.org/pdf/hep-th/9304065#page=8), including the relation $1/H+1/H'=1/6$, at $(H,H')=(H_b,H_s)$. The soliton order gives $(H_s,H_b)$. The $2/1$ ratio fixes $u$ on the physical branch and thereby its complement $v$. The $4/2$ ratio reads off $v$ directly. [Exact Laurent-polynomial check](../soliton_bootstrap_scripts/first/masses.py) · [calculation](../soliton_bootstrap_scripts/first/masses.py).

**Classical calibration.** The $E_6$ diagram has arms of lengths $2,2,1$. The two outer tips, the single tip, the two inner vertices and the centre have Perron masses $1,\sqrt2,(\sqrt6+\sqrt2)/2,1+\sqrt3$ in units of $m_1$. The fold multiplies these by orbit sizes $2,1,2,1$ for the classical solitons, with common factor $24/\beta^2$ (chapter 10). The fixed single tip is the lightest soliton. Its first singlet has mass asymptotic to $(24m_2/\beta^2)\pi/T=m_2$ with the gradation map. This fixes the scale independently of an S-matrix fit.

## 4. One-loop cross-checks

**Correct under the book's semiclassical hypotheses.** I computed both slopes independently of the amplitude expansion.

* **Particles.** With normal ordering and $g=i\beta$ the derivative $L_i=\partial_{\beta^2}\log m_i^2|_0$ is
$$
 L_i=\frac1{8\pi m_i^2}\sum_{j,k}c_{ijk}^2
 \int_0^1\frac{dx}{xm_j^2+(1-x)m_k^2-x(1-x)m_i^2}.
$$
  The sum runs over ordered pairs. For nonzero couplings put $\cos\phi=(m_j^2+m_k^2-m_i^2)/(2m_jm_k)$. Completing the square gives the integral $\phi/(m_jm_k\sin\phi)$. All these angles are multiples of $\pi/12$. For $i=2,3,4$ the derivatives of $m_i^2/m_1^2$ are $-1/48,-1/96,-(1+\sqrt3)/48$. Each gives $du/d\beta^2=1/192$. Independent quadrature gives the same three slopes. [Analytic calculation](../soliton_bootstrap_scripts/first/triangles.py) · [calculation](../soliton_bootstrap_scripts/first/triangles.py) · [quadrature](../soliton_bootstrap_scripts/first/perturbation.py) · [calculation](../soliton_bootstrap_scripts/first/perturbation.py).
* **Solitons.** I built the bicoloured $E_6$ Coxeter element in simple-root coordinates. I used the powers in chapter 13 to generate the transmission data of chapter 19. Each block $x$ contributes a zero at $\cos((x-1)\pi/12)$ and a pole at $\cos((x+1)\pi/12)$. Sum orders over the **soliton** orbit and take one representative per fluctuation orbit. Applying the positive-root sum of chapter 20 with algebraic multiplicities gives $dv/d\beta^2=-1/192$ from each of $U/V,Y/V,Z/V$. This calculation assumes the book's transmission formula, folding and counting rule. It does not prove the Hirota hypotheses. [Derivation in code](../soliton_bootstrap_scripts/first/folded.py) · [order tables and slopes](../soliton_bootstrap_scripts/first/folded.py).

There is a direct reconciliation. In the common **parent** order $U,V,Z,Y$ the relative soliton shifts $f_i$ defined by $M_i=M_i^{\rm cl}(1+f_i\beta^2+\cdots)$ satisfy
$$
 f_i-\tfrac12 L_i=-\frac3{16\pi}
$$
for every $i$. The sine factors for unequal spacings have a constant ratio up to $O(\beta^4)$. The relative mass corrections therefore agree for corresponding parents. The two CDS orderings exchange the complementary parameters. This gives
$$
 H_b=12-\frac{3\beta^2}{4\pi}+O(\beta^4),\qquad
 H_s=12+\frac{3\beta^2}{4\pi}+O(\beta^4).
$$
One common $T$ is compatible with both. For example the angle $w/T=2/H_s=1/3-2/H_b$ in units of $\pi$ serves both $VV\to Y$ and particle $22\to4$.

## 5. The full first-breather comparison

**Correct as an identity between proposed functions.** I computed the endpoint multisets in two ways.

1. In path order $V,Y,Z,U$, use formal translations $a=[w/2]$, $c_0=[1/4]$, $D(x)=x+x^{-1}$. The mesh $L$ has diagonal $(D(a),D(a),D(ac_0),D(ac_0))$ and adjacent entries $-1$ except $L_{32}=-D(c_0)$. I evaluated
$$
 N=\frac{(1+a^{12}c_0^6)\operatorname{adj} L}{\det L}
       \operatorname{diag}(1,1,D(c_0),D(c_0)).
$$
   All entries are positive Laurent sums. Reflection of the shifts $r\mapsto T-r$ preserves each multiset. Hence the factors $g_{r+w/2}/g_{r-w/2-1}$ in Appendix A of the proposal pair into $D_y=g_y/g_{T-1-y}$ with ends $y=r+w/2$.
2. I started from the four vector ends. For each charged fusion at gap $p$ I took both shifts $\pm p/2$ of every parent end. A top-channel factor $\sin\pi(r+t)/\sin\pi(r-t)$ deletes the two ends $r,T+r$, by Gamma reflection. The nonempty deletion lists are $(w-b/2,b/2)$ for $UV$, $(w/2)$ for $YV$, and $(w/2-1/4,w/2+1/4)$ for $ZU$. These multipliers are inputs from the proposed fusion prescription. The resulting lists agree exactly with step 1 including all multiplicities.

For step $s_i=1/2$, pair the ends $\{y-1/2,y\}$ before transporting the singlet. Gamma duplication gives $D_{y-1/2}(t;T)D_y(t;T)=D_{2y}(2t;2T)$ in the regularized product. Use the upper ends for this leg and all ends for step 1. For clarity, with $H_z(t)=\Gamma(z+t)/\Gamma(z-t)$ the recurrence is
$$
 H_z(x)/H_z(x+1)=1/[(z+x)(z-x-1)].
$$
In the $D_y$ product the translates alternate in sign in the exponents. Pairing the even and odd translates gives the quotient of tangents, hence a factor $P(y-d_i)$ up to a sign for $d_i=(T-s_i)/2$. Every entry has an even number of retained ends. The second fusion also squares the common sign. The spectator product $K_{ij}$ is then shifted by both $\pm d_j$. I also generated every $K_{ij}$ by shifting just $K_{VV}$ and $K_{UV}$ along the constituent words. The two derivations agree on all 16 ordered pairs.

I reduced arguments modulo $2T$, combined $(y)(-y)=1$ and retained $(T)=-1$. The symbolic comparison to the [expanded CDS list](https://arxiv.org/pdf/hep-th/9304065#page=9) gives zero difference throughout. Entries below give the number of uncancelled elementary blocks. The sign is negative on the diagonal and positive elsewhere.

| CDS | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| 1 | 14 | 8 | 20 | 16 |
| 2 | 8 | 14 | 16 | 24 |
| 3 | 20 | 16 | 30 | 32 |
| 4 | 16 | 24 | 32 | 38 |

[Input data](../soliton_bootstrap_scripts/first/cds.py) · [exact calculation](../soliton_bootstrap_scripts/first/blocks.py) · [all comparisons](../soliton_bootstrap_scripts/first/blocks.py).

### Independent matrix tests

**Correct at the test points.** I constructed the $\mathbf{27}$ on the 24 short roots and three zero vectors indexed by the short affine simple roots. They carry the short-string coefficients $q+q^{-1}$ on the diagonal and 1 for adjacent short roots. I checked the defining relations with $q=-e^{-i\pi w}$. I generated the two tensor products cyclically from their common highest tensor using the chapter-21 coproduct. Each weight space has dimension at most 33. I interpolated the checked braid after clearing the four proposed simple denominators and tested the polynomial intertwining equations at additional arguments, including the poles. The residue ranks in increasing lift order are $378,79,27,1$. [Braid](../soliton_bootstrap_scripts/first/braid.py) · [calculation](../soliton_bootstrap_scripts/first/braid.py).

I extracted the outgoing $U$ image, solved for the $UU$ singlet at $T-1/2$ and solved the affine embedding for $VV\to V$. I passed the singlets through **all 27** spectator states using adjacent checked braids and the direct Gamma factors of §2. For the $U$ state each constituent braid was itself fused from two vector braids. The final comparison uses CDS only after the contractions.

| $w$ | $t$ | $VV\to V$ bootstrap residual | relative error $S_{22}$ | relative error $S_{12}$ |
|---|---|---:|---:|---:|
| $\sqrt7$ | $0.191-0.234i$ | $8.45\,10^{-13}$ | $3.64\,10^{-13}$ | $4.49\,10^{-13}$ |
| $e$ | $-0.322+0.177i$ | $4.52\,10^{-14}$ | $2.41\,10^{-14}$ | $2.05\,10^{-14}$ |

The self-fusion test uses the entire map with $F(0)=-1$. Flipping that sign negates the single amplitude and preserves the two-factor product. [Contractions](../soliton_bootstrap_scripts/first/scattering.py) · [calculation](../soliton_bootstrap_scripts/first/scattering.py).

At $\sqrt7$ I further restricted the four vector crossings to $U\otimes U$ sector by sector. The arguments are $t+b,t,t,t-b$. At each of $T-1/2$ and $c$, only one normalized denominator vanishes. No Gamma zero or pole changes the order. The leading maps have ranks 1 and 3732 respectively. The rank-one line agrees with the singlet used above to $6.6\,10^{-12}$. This calculation uses the leading coefficient, avoiding a residue magnitude threshold to infer pole order. [Code](../soliton_bootstrap_scripts/first/channels.py) · [calculation](../soliton_bootstrap_scripts/first/channels.py).

The exact 16-entry comparison assumes the proposed scalar, periods, singlet fusion and no additional homogeneous factor. The direct tensor calculations cover $S_{22}$ and $S_{12}$. I have not separately contracted the external $378$ and $3732$ singlets or established that all proposed poles describe particles.

## 6. The lift search and the CDD argument

**Correct about the shift error.** Write $F_y$ for one normalized contribution. Raising $y$ by one multiplies the seed by $(z+y+1)/(z-y-1)$ and reverses the sine sign. The same even/odd product as in §2 gives $F_{y+1}/F_y=P(y+1)$. Thus
$$
 \frac{F_{y+k}}{F_y}=
 \begin{cases}
   \prod_{r=1}^{k}P(y+r)&k>0,\\
   1&k=0,\\
   \prod_{r=k+1}^{0}P(y+r)^{-1}&k<0 .
 \end{cases}
$$
[`f4lift3.py`](../../code/rmatrix/smatrix/f4lift3.py) lines 20–27 fit the first positive step. Lines 49–55 reuse it at the starting point in both directions. For $k=-1$ the needed factor is $1/P(y)$. The wrong ratio had relative errors $7.5$–$13.4\%$ in my three tests. [`f4search.py`](../../code/rmatrix/smatrix/f4search.py) imports the same routine.

**Correct about the scope of the obstruction.** Lowering the first two original lifts by one gives the finite multiplier
$$
 Z_{\rm CDD}(t)=1/[P(w+1)P(3w+3/2)] .
$$
The two denominator arguments are separated by $p=T/3$. The translated product at $\pm p$ introduces $P(w+1-p)$ and $P(w+1+2p)$, which cancel because $P(x+T)=P(x)^{-1}$. Hence $Z_{\rm CDD}(t+p)Z_{\rm CDD}(t-p)=Z_{\rm CDD}(t)$ exactly. It changes the upper ends of two pole towers. It preserves the vector self-fusion. This distinction matters if “CDD” is reserved for factors preserving all bound states.

For the original [`f4cdd_lin.py`](../../code/rmatrix/smatrix/f4cdd_lin.py) target, $S_{11}$ at $2T/(w+1)$ divided by the unshifted breather product, the obstruction survives. Any finite crossing-unitary multiplier acts by the second difference $Z(t)^2/[Z(t+1)Z(t-1)]$. On every line of elementary sinh exponents modulo $2T$ and unit translation, the total and first moment must vanish. For this target 16 lines have nonzero total. For $S_{22}(H_b)$ both moments vanish everywhere, and the explicit multiplier realizes the target.

**Additional defect.** Even with $j=0$ as its initial data, `best_match` in `f4lift3.py` lines 58–61 only tries $H=kT/y$ for $1\le k\le6$ and positive surviving arguments $y$. The list is
$$
 1,\ w,\ 2w+1/2,\ 3w+1/2,\ 3w+1,\ 4w+1,\ 5w+3/2,\ 6w+1/2 .
$$
None is $k(w+1/2)/2$ identically, or at the archived $w=2.37$. Therefore the zero-shift run itself misses $H_b$. The broader affine-position search in `f4search.py` can recover $H_b$ from $w=T/3-2T/H$, provided the correct product is supplied.

**Wrong as a description of the saved direct run.** Chapter 27 line 135 and the review describe a test at $2T/w$. The [archived run](../../code/rmatrix/smatrix/out/f4breather_0,0.5,1,1.5.txt) actually says `S[B,B] vs CDS S_22 at H = 2T/(w+1) = 9.32938: different`. [`f4sol.py`](../../code/rmatrix/smatrix/f4sol.py) lines 12–14 set `m1` independently of `AOFF`. [`f4breather.py`](../../code/rmatrix/smatrix/f4breather.py) line 57 still uses `m1`. Both alternate comparisons fail, but this log only documents the latter. All 14 signed arguments and the overall sign in the log agree exactly with $S_{22}(H_b)$ at the printed precision. I used $2.37$ only for the saved decimal comparison and the associated candidate list.

**Independent rescan.** At fixed $T=6w+3/2$ I checked all $5^3$ lift combinations against recomputation from the shifted seeds. Among 375 cases including the optional extra sign block, the unique match to $S_{22}(H_b)$ was $(-1,-1,0)$ with no extra block. Testing $2T/(w+s)$ for all four diagonal targets and $s=-4,-4+1/8,\ldots,4$ as identities in $w$ gave only $(2,1/2)$. These scans establish uniqueness within those sets. [Code](../soliton_bootstrap_scripts/first/lifts.py) · [script](../soliton_bootstrap_scripts/first/lifts.py).

## 7. Suggested corrections for the editor

These are proposed replacements at the reviewed commit. I changed no book file.

| Location | Verdict and proposed wording |
|---|---|
| Chapter 27 lines 9, 28–38, 75 | **Wrong in general.** “The original lifts fail the chosen test. Lowering the first two lifts by one preserves the vector self-fusion and produces the continued CDS particle-2 amplitude at $H_b=2T/(w+1/2)$.” Limit the finite-factor obstruction to the stated particle-1 target. |
| Chapter 27 lines 42–54, 79–100, 115–117 | **Conditional on the old assignment.** “The direct comparison with particle 1 gives half the gradation coupling. The folded mass scale assigns this breather to particle 2, whose Born term gives $1/w=\beta^2/(4\pi)+O(\beta^4)$.” Scope the required scalar corrections to the old target. |
| Chapter 27 lines 135–137, 150, 162, 170, 184 | **Wrong exclusion.** “The same $T$ yields the two complementary parameters $H_s=2T/w$ and $H_b=2T/(w+1/2)$. All first-breather products of the proposed bootstrap agree with the continued CDS products.” Keep the physical identification conjectural. The exercise can ask the reader to derive both parameters from the mass ratios. |
| Chapter 20 line 149, chapter 21 line 95 | **Wrong inference.** “The $j=0$ lifts pass the one-loop mass and particle-2 tree checks.” |
| Chapter 23 lines 28, 32, 84, 102 and preface line 32 | **Scope needs updating.** “The $f_4^{(1)}$ candidate passes the lowest-breather and one-loop tests. Its full physical bootstrap remains open.” |
| Appendix E line 26 | **Wrong as a family-wide result.** Drop the blanket obstruction. An entry describing the physical identification should carry **[Conjecture]** after a dedicated book pass and priority check. |

The report verifies an identity of proposed amplitudes and perturbative compatibility. It leaves open higher breathers, the full pole interpretation including the order-five $ZZ$ pole, uniqueness outside the tested choices and the nonperturbative identification with the Lagrangian. Here $Z$ denotes the $3732$ soliton.
