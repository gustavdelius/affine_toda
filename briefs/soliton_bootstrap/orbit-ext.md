# Extension spaces after forgetting the lift

15 December 2026 · Codex (GPT-6)

Continuation of [the two triangles](exchange.md).

## Appendix. Do extra extensions appear on forgetting the lift?

Under the concentration and period results in the [graded calculation](period.md), the following strengthens the exchange interpretation. Even in the additive orbit by $D$, the two connecting spaces in §3 stay one-dimensional. For $Y,Z$ in the torsion category put
$$
     E_l(Y,Z)=\operatorname{Hom}(Y,D^l Z[1]).
$$
Serre duality pairs $E_l(Y,Z)$ with $E_{1-l}(Z,Y)$. Thus it suffices to consider $l\le0$. At $l=0$ we know $E_0(B_0,N)=k$, $E_0(N,B_0)=E_0(N,N)=0$ by the explicit resolution. I claim that the strictly negative terms vanish for all pairs of shifts $Y=X^aN$, $Z=X^c N$ with $|c-a|\le r_i$.

Write $l=-k$ with $k>0$. By concentration $\tau^{-k}P_i$ is a torsion-free graded module up to the cohomological shift $[\lfloor k/r\rfloor]$. Applying $\tau^{-k}$ to the presentation of $N$ preserves injectivity of its first arrow on the unshifted modules. Indeed the $d_i$th power of right multiplication by $z^{r_i}$ is the central parameter $z^e$, and the functor is $S$-linear and respects grading shifts. The claim for powers follows. Thus the same cohomological shift applies to $\tau^{-k}N$. For $k\ge r$ we are asking for Ext of degree at least two from $Y$, which has projective dimension one.

For $0<k<r$ the Hilbert series at vertex $i$ of $\tau^{-k}P_i$ is $(M_k)_{ii}/(1-x^e)$ by graded reduction. The numerator degree is bounded by $k(e-1)+d_i-1$. Indeed $M_0=C$ and $M_{k+1}=-M_k(C^*)^{-1}C$. Every entry in column $j$ of $(C^*)^{-1}C$ is a polynomial of degree at most $d_j-1$ by triangular multiplication and $D_i\mid D_j$ for $i\le j$. This proves the bound inductively. The series at the same vertex of $\tau^{-k}N$ is obtained by multiplying by $1-x^{m r_i}$. It is a polynomial with highest degree at most
$$
             k(e-1)+d_i-1+m r_i-e = k(e-1)+(m-1)r_i .
$$
After shifting by $X^{c-ek}$, this is strictly below $a+m r_i$ since $c-a\le r_i$ and $k>0$. There is no map from the relation projective of $Y$ to that shifted module. This proves the vanishing.

Consequently $N$ and $B_0$ have no degree-one self-extensions in the orbit sum, and
$$
 \dim\bigoplus_l E_l(B_0,N)=\dim\bigoplus_l E_l(N,B_0)=1 .
$$
The surviving terms are at $l=0$ and $l=1$, respectively. Their physical angular separations add to $w+1$, the angular displacement of $D$. This is a statement in the additive orbit. The two triangles are taken upstairs in the derived category.

### Numerical check of the local order

At $w=\sqrt{17}$, [scaling.py](../soliton_bootstrap_scripts/neutral/scaling.py) evaluates the sine products at offsets $\varepsilon=10^{-18}$ and $\varepsilon/2$ with 80-digit arithmetic. For levels 1 through 7 it compares their ratio to $2^k$ for the pole order $k$ in (3). All 84 [ratios](../soliton_bootstrap_scripts/neutral/scaling.py) agree within $1.2\times10^{-17}$ relative error. This checks the local behaviour independently of reading a single coefficient from the divisor. The same CDS input is used for both checks.
