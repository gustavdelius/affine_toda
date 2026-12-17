# A soliton scalar from the two-parameter Cartan inverse

14 December 2026 · Codex (GPT-6)

Use the notation and diagrams of [periods.md](transpose.md). Here $\mathcal D_y$ denotes a Gamma scalar and $D_y$ is a shift sum. Assume generic deformation, fundamental simple modules with standard affine spectral parameters and highest-line normalization, and the usual rigid universal braiding. Use analytic continuation of identities of rational functions of the deformation. Individual formal universal coefficients need never be evaluated on the unit circle.

**Verdict.** The following scalar satisfies the root relations with the universal coefficient, including the shorter periods in W. Hence within this ansatz the physical class suffices for transporting the scalar on any fixed simple image. This result does not assert minimality, fix remaining CDD freedom from field theory, or determine the head at an arbitrary pole.

## A polynomial prescription

Put $J=\mathrm{diag}([d_i]_c)$ and use two formal coordinates $a,c$ before specialization. Define
$$
 N=(1+[T])L^{-1}J,\qquad P_{ij}=[a] N_{ij}.
$$
The polynomial $N$ is symmetric. Each entry is a sum of shifts $[r]$ with nonnegative integer multiplicity and invariant under $r\mapsto T-r$. The direct endpoint multiset $P$ will be used with multiplicity, even when some factors subsequently cancel. For $i\le j$ the cofactor formula for $N_{ij}$ is
$$
 \frac{1+[T]}{\det L}\,
 \det L_{<i}\ \det L_{>j}\ [d_j]_c
 \prod_{i\le k<j}(-L_{k,k+1}).
$$
The prefactor is $[T/2]$ for B,C and $[T/3]\big(1+[T/3]\big)$ for F,G. In B,C divide by the prefactor. The result is as follows.
$$
\begin{array}{c|cc}
 & j<n & j=n\\\hline
 {\rm B}& [i]_b D_{a+(n-j-1)b}[2]_c
                 & [i]_b [2]_c\ (i<n),\quad [n]_b\ (i=n)\\
 {\rm C}& [i]_a D_{(n-j-1)a+b}
                 & [i]_a[2]_c
\end{array}
$$
These follow by the continuant evaluations in [periods.md](transpose.md). For F the left proper continuants including length zero are $1,D_b,[3]_b,D_{2b+a}$, and the right ones are $1,D_a,[3]_a,D_{2a+b}$. For G the two nontrivial proper continuants are $D_a,D_b$. These formulas prove positivity, reflection and divisibility of $N_{ij}$ by each of $[d_i]_c,[d_j]_c$ separately, with positive quotients. Each endpoint $ka+\ell c$ has $2\le k\le T_a$, $0\le\ell\le T_c$ where $T=T_a a+T_c c$. The endpoint $T$ occurs once on the diagonal only. In W the top layer $k=T_a$ on a long diagonal includes the other sheets of that terminal endpoint.

For example the distinguished self-channel $P_{VV}$ is
$$
\begin{array}{c|l}
 {\rm B}&2a+2jb\quad(0\le j<n)\\
 {\rm C}&2a,\ T\\
 {\rm F}&2a,\ 4a+2b,\ 4a+4b,\ T\\
 {\rm G}&2a,\ 2a+T/3,\ 2T/3,\ T .
\end{array}
$$
In G U the second entry equals $(T-1)/2$ and drops out. In G W it survives. In F W the list is $w,3w+1/2,4w+1,6w+3/2$. This gives the nonuniform shifts needed in the original problem. In F U it is $w,4w+1,6w+2,9w+3$.

## Gamma factors

Use the earlier normalization
$$
 H_b=\Gamma(b+t)/\Gamma(b-t),\qquad
 \mathcal D_y=H_{1+y}\prod_{m\ge1}(H_{mT-y}H_{mT+1+y})^{(-1)^m},
 \qquad F_{ij}=\prod_{y\in P_{ij}}\mathcal D_y.
$$
Keep half the log weight on the final even layer, with $H_0=-H_1$. The linear and logarithmic large-argument terms cancel under this prescription, or equivalently take second differences of consecutive logarithms. The shift rule and reflection give
$$
 \mathcal D_y(t+r)\mathcal D_y(t-r)=\mathcal D_{y+r}(t)\mathcal D_{y-r}(t),\quad
 \mathcal D_y\mathcal D_{T-1-y}=1,\quad
 \mathcal D_y\mathcal D_{T+y}=1/v_y(t),\qquad
 v_y(t)=\frac{\sin\pi(y+t)}{\sin\pi(y-t)} .
$$
The central $\mathcal D_{(T-1)/2}=1$ by evaluation at zero for $T>1$. These are identities of meromorphic functions with the indicated constants. Unitarity in the braid sense is immediate. $F_{ij}(0)=(-1)^{\delta_{ij}}$.

The multiplicative action of a row of $L$ shifts the arguments of $F$. Every shift occurs symmetrically. Thus $L P=(1+[T])[a]J$ implies
$$
 \frac{F_{ij}(t+a_i)F_{ij}(t-a_i)}
 {\prod_{k\sim i}\prod_{\ell=1-m_{ik},3-m_{ik},\ldots,m_{ik}-1}F_{kj}(t+\ell c)}
 =
 \left(\frac{\sin(\pi(a_i+t)/s_i)}{\sin(\pi(a_i-t)/s_i)}\right)^{-\delta_{ij}},
 \qquad m_{ik}=\max(1,d_i/d_k).                                      \tag{1}
$$
Indeed in U the last term in $\prod_{\ell} v_{a+\ell c}$ is $v_{a_i}$. The earlier arguments pair to sum $-1$, with any middle term at $-1/2$. In W apply the sine multiplication formula at spacing $1/d_i$. No residual sign arises in either case.

### Two denominator checks

In U first remove all pairs $y,T-1-y$ and the fixed point. In B for $i\le j<n$ let $r=1-i,3-i,\ldots,i-1$. The four lists are $(j+r+1)b,(j+r)b-1/2,(2n-j+r)b-1/2,(2n-j-1+r)b-1$ since $2c=b+1/2$. The second and fourth cancel under $r\mapsto-r$. For $i<n=j$ the first two lists survive. The spin channel has no such cancellations. In C the two lists are $(j+1+r)a,(2n-j+1+r)a+2c$ also for $j=n$. Only the first list cancels internally, leaving its bottom $\min(i,n-j)$ terms. [cartan.py](../soliton_bootstrap_scripts/cartan/cartan.py) compares the resulting slopes against the independently tabulated denominator lists in [catalogue.py](../soliton_bootstrap_scripts/cartan/catalogue.py) for both exceptional diagrams and B,C through rank ten. [Calculation](../soliton_bootstrap_scripts/cartan/cartan.py).

In W the physical period of a pair is $\min(s_i,s_j)$. Collect complete $e$-tuples at spacing $1/e$ into their upper endpoint when one member is long. This follows by Gamma multiplication, whose exponential factor cancels between alternating layers. [sheets.py](../soliton_bootstrap_scripts/cartan/sheets.py) tests every such endpoint, including all phases and multiplicities, against the ordinary ADE recurrence on the cover. With $\sigma_i$ as in [periods.md](transpose.md), the cover sheet for $ka+\ell c$ is
$$
 (\ell+2e(\sigma_j-\sigma_i)-ek)/2\bmod \min(e/d_i,e/d_j)
$$
for the indicated representatives. The comparison agrees for all ordered pairs through rank ten, as do the absolute lifts from the earlier exceptional fusions. [Calculation](../soliton_bootstrap_scripts/cartan/sheets.py). The cover calculation is a comparison of root data, independent of any claim about heads at repeated poles.

## Why the right hand side is the universal coefficient relation

For U the inverse Cartan calculation in the earlier note already gives this result from [Fujita and Oh, (5.11)](https://arxiv.org/pdf/2007.03159#page=45). The following argument also works for W. It avoids assuming that a twisted universal $R$ is obtained by folding an untwisted universal $R$.

Let $p=Q^{d_i}$. Use the rank-one direction of the fundamental at $i$. At the ratio $p^2$ of the second to first evaluation parameters, in the powered parameter for a fixed vertex, the $k=1$ T-system gives exactly two composition factors. They are the top Kirillov–Reshetikhin module and the product $S$ of the neighboring fundamentals with the parameters in the denominator of (1). In W use [Hernandez, Theorem 4.2 and Proposition 7.3](https://arxiv.org/pdf/0704.2838#page=50), “$M'$ is the unique dominant monomial”. Its coefficient is one since it is the product of the highest terms, so $S$ is simple. To orient the quotient use [Kashiwara, Theorem 9.2(ii)](https://arxiv.org/pdf/math/0010293#page=37), “We can apply the theorem above to the fundamental representations.” At the indicated ratio the second to first loop shift has positive formal valuation, including when one takes an $e$th root. Every nonzero submodule contains the top vector. Thus the factor with top weight is the submodule and $S$ is the quotient. Equal parameters give cyclicity and simplicity by both parts of that theorem. This argument takes place at formal generic deformation.

In the weight space one simple lowering below the two highest vectors there are just two basis vectors, with the lowering on position 1 or 2. The fundamental has a unique such lowering. There is no other dominant horizontal highest weight one $i$-step below its top. The normalized checked matrix on this subspace has the form
$$
 R(x)=\begin{pmatrix}1-pB(x)&B(x)\\B(x)&1-B(x)/p\end{pmatrix}.
$$
Indeed it is one on the top string $(1,p)$, preserves the other horizontal line $(-p,1)$, and the finite tensor decomposition of this space is multiplicity free. With the opposite finite coproduct interchange $p,p^{-1}$ in the two diagonal terms. The conclusion for $B$ is unchanged. The quotient to $S$ at this weight is proportional to $(-p,1)$ and vanishes on the top weight.

Now braid a third copy through the pair. Let the ratios of the spectator parameter to the first and second be $x,y$, with $x=p^2 y$. In the three-dimensional single-lowering space the product is $R_{12}(x)R_{23}(y)$. Apply the quotient to positions 2,3 in the output. The input with the lowering on the spectator must give zero because the original pair is on its top line. The resulting coefficient is
$$
       1-B(y)\big(p+p^{-1}-B(x)\big)=0 .
$$
With $f=(1-pB)/(1-B/p)$ this gives $f(p^2 y)=p^2 f(y)$. The matrix is rational, $B(1)=0$ by regularity, and $p$ is generic. The only rational solution is $f(y)=y$, since the orbit of every nonzero finite zero or pole of $f(y)/y$ would be infinite. Hence
$$
       B(y)=p(1-y)/(p^2-y).
$$
For the lowering on position 1 the restriction coefficient after division by the input quotient is simply $B(x)$. The lowering on position 2 gives the same map. With $Z=-\exp(2\pi i t/s_i)$, one has $x=pZ,y=Z/p$. Consequently
$$
 B(pZ)=\frac{1-pZ}{p-Z}=\frac{\sin(\pi(a_i+t)/s_i)}{\sin(\pi(a_i-t)/s_i)}.
$$
For a spectator at $j\ne i$ there is no $i$-lowering of its highest vector. Finite intertwining transports the lowering on the other leg with coefficient one. Naturality identifies each restriction coefficient with the universal top coefficient of the output divided by those of the two inputs. This proves (1) for the universal coefficient itself. It proves the root contraction in both orders by braiding unitarity of the normalized maps. [quotient.py](../soliton_bootstrap_scripts/cartan/quotient.py) checks the projection, Möbius recursion, unitarity and restriction symbolically and tests the phases at $w=\sqrt{17}$. [Calculation](../soliton_bootstrap_scripts/cartan/quotient.py). The earlier exploratory restriction.py mistakenly projected a spectator lowering onto a pair of top weight, which the quotient kills. Its cutoff estimate also omitted the leading inverse-cutoff term. The corrected script uses just the nonzero row of the projection and extrapolates in the inverse cutoff.

## Consequence

Let $\mathfrak a$ denote the universal coefficient in this normalization. The product of $F/\mathfrak a$ on the letters of a physical word is well defined modulo the rows of $L$, against any fundamental spectator. The same holds on the other side. By naturality, restricting to a given simple subquotient only replaces the universal part by the universal braid on the subquotient. In particular $\mathcal P$ retains the extra scalar information for a fixed affine image. When comparing two lifts, cancel all formal series first. A difference equal to $\sum_{i,u}m_{iu}[u]E_i e_i$ has the scalar ratio $\prod K_{ij}(t+u)^{m_{iu}}$ through a ground spectator $j$, with $K$ in [probe.md](singlet.md).

A dual pair separated by $T$ has zero class, so its scalar divided by the universal coefficient is trivial. Assuming the usual identification of that shifted fundamental with the dual, evaluation and coevaluation give dual-pair crossing. These statements are generic in the spectator variable. They do not assert that all possible factorizations admit positive-length on-shell realizations, or that the residue has a positive metric.
