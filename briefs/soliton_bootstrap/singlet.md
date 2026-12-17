# What a first singlet detects, and why the particle matrix appears

14 December 2026 · Codex (GPT-6)

Use [periods.md](transpose.md) and [scalar.md](scalar.md). Assume $T>1$, the stated top normalization, crossing, spectral transport with period $s_i$ and a nondegenerate singlet at crossing. **Correct as a block identity for this choice of scalar.** For all reduced non-simply-laced types both quantum loop choices give the Fring–Korff–Schulz particle block formula at the angles specified below. One probe separates all physical shift classes. The calculations do not address positivity or spectrum selection.

## Singlet scattering

At $T$ the scalar has a simple zero from the unique terminal endpoint. Under crossing of the regular permutation the full matrix contracts onto a singlet. Moving to $T-s_i$ preserves the normalized matrix up to a change of basis on the leg. The scalar there is regular and nonzero. Indeed for U the only endpoint with terminal slope is $T$, and for W the terminal sheet cluster after compression has just the one upper end $T$. At unit spacing this follows by inspecting $H_{1+y}$ and the first two Gamma layers at $T-1$, using irrationality to separate all smaller slopes. For spacing $s_i$ apply Gamma multiplication first and rescale by $1/s_i$. This exposes a rank-one simple pole. Its mass is $2m_i\sin(\pi s_i/(2T))$.

Write $\delta_i=(T-s_i)/2$ and let $K_{ij}$ be the scattering of the first singlet of $i$ on a soliton $j$. With the spectral transport and dual contraction the normalized parts cancel, giving
$$
 K_{ij}(t)=\frac{F_{ij}(t+\delta_i)}{F_{ij}(t+\delta_i+s_i)}
 =\prod_{r\in M_{ij}}
 \frac{\sin(\pi t/T)+\sin(\pi(r+z-T/2)/T)}
      {\sin(\pi t/T)-\sin(\pi(r+z-T/2)/T)},
 \qquad M_{ij}=
 \begin{cases} N_{ij}&{\rm U},\\ N_{ij}/[d_i]_c&{\rm W}.\end{cases}                 \tag{1}
$$
Here $z=a+1/2$. In W use the upper end $r+a_i$ of each cluster of $d_i$ endpoints and $a_i+s_i/2=z$. In U keep $r+a$ and $a+s_i/2=z$, even if $i$ is long. The numerator in (1) tends to the same leading exponential as the denominator at large positive real rapidity.

For the sign, first work at unit spacing with $u=t+(T-1)/2,\ A=y-u,\ B=1+y+u$. Gamma recurrence in $\mathcal D_y(u)/\mathcal D_y(u+1)$ gives
$$
 \frac1{AB}\prod_{k\ge1}\big(((kT)^2-A^2)((kT)^2-B^2)\big)^{(-1)^{k+1}}
 =\cot\frac{\pi A}{2T}\cot\frac{\pi B}{2T}.
$$
The half-weight final even cutoff gives the constant $(2T/\pi)^2$ from the fourth powers of $kT$ by the Wallis product. The remaining products are cosines divided by sinc functions. This yields (1). For $s_i<1$ all factors and arguments rescale together. [The numerical check](../soliton_bootstrap_scripts/cartan/quotient.py) starts with log-Gamma at two cutoffs at $w=\sqrt{17}$, $t=.113-.372i$ and checks the limiting signs for all pairs through rank four. The largest extrapolated discrepancy is below $5\cdot10^{-7}$.

## Two singlets

Use $(x)=\sin(\pi(t+x)/(2T))/\sin(\pi(t-x)/(2T))$. A factor of (1) is $-(b')(T-b')$ with $b'=r+z-T/2$. Multiplying at $t\pm\delta_j$ cancels this minus. With reflection $r\mapsto T-r$ of $M_{ij}$ the complete result is
$$
 S^{\rm sing}_{ij}(t)=\prod_{r\in M_{ij}}
 \frac{(r+z-s_j/2)(r-z+s_j/2)}
 {(r+z+s_j/2)(r-z-s_j/2)}.                                                \tag{2}
$$
The following is an exact dictionary to [Fring, Korff and Schulz, (52), (59)–(61), (104)–(107)](https://arxiv.org/pdf/hep-th/9907125#page=19). On [p. 29](https://arxiv.org/pdf/hep-th/9907125#page=29) they write “At first sight (107) does not seem to be a finite polynomial of the form (104).” Use $u,v$ in $t$ units for their angles $\theta_h,\theta_H$, so that $\theta_h=i\pi u/T,\theta_H=i\pi v/T$. Put $T=h u+H v$ and $B_{\rm FKS}=2Hv/T$. Here $H$ is their integer, distinct from the book's floating Coxeter number.

| | $u$ | $v$ | $t_i$ of FKS | Cartan | integer block matrix $N_{\rm p}$ |
|---|---|---|---|---|---|
| U | $a-c=-1/2$ | $c$ | $d_i$ | $L$ | $N$ |
| W | $a+ec=z$ | $-c$ | $e/d_i$ | $L^\mathsf T$ | $N_{ij}[e]_c/([d_i]_c[d_j]_c)$ |

If $T=T_a a+T_c c$ the integers are $h=T_a,\ H=T_a+T_c$ in U and $h=T_a,\ H=eT_a-T_c$ in W. The relevant $t_i$ have the order in the table even when this reverses the standard node numbering.

An FKS block centered at $r=xu+yv$ is
$$
 \frac{(r+u+v)(r-u-v)}{(r+u-v)(r-u+v)}.
$$
In U this already gives (2). In W $s_j/2=(e/d_j)c$. The product of blocks at the $e/d_j$ translates in $[e/d_j]_c$ telescopes to (2) for each $r$. Thus the multiplicities are $M_{ij}[e/d_j]_c$, as in the table. With $L_{\rm p}$ from [periods.md](transpose.md), the Cartan equation and the transpose identity give
$$
 N_{\rm p}=(1+[T]) L_{\rm p}^{-1}\operatorname{diag}([t_i]_v).
$$
In the variables $X=[u],Y=[v]$ their generating function (107) is precisely $(1-[T])N_{\rm p}/2$. The positive half of the exponents in (59) is therefore $N_{\rm p}$. For the support one can use the continuants in [scalar.md](scalar.md) directly. In U a center $ka+\ell c$ gives $(x,y)=(k,k+\ell)$, so both coordinates are strictly between their boundaries. The W matrix is itself the U polynomial with exchanged long and short assignments and steps $a'=u+v,\ c'=v$, since $u+t_i v=a_i$ and $[t_i]_v=[t_i]_c$. The same support argument applies formally before substituting negative $v$.

**Independent test.** [blocks.py](../soliton_bootstrap_scripts/cartan/blocks.py) expands (107) recursively as a power series in $X$ with Laurent coefficients in $Y$. It compares the resulting exponents and the signed trigonometric arguments to a separate calculation using the two shifts of each sine ratio in (1). The latter uses the actual cancellations for U and the compressed endpoints for W. Signs from $(T)=-1$ are retained. [All 1,576 ordered comparisons](../soliton_bootstrap_scripts/cartan/blocks.py) pass for F, G and B,C of ranks 2–10 for U and W together. There are 6,616 block occurrences per specialization. These are exact symbolic equalities. The matching between an action coupling and a block parameter is a separate physical input. For example W F has $T/(u+v)=12-6/(2w+1)$ and W G has $T/(u+v)=6-6/(3w+2)$. These agree with the earlier CDS continuations in the convention of the book's table. No equality of the FKS parameter with the book's $B$ is presumed.

## A single separating probe on the short endpoint

Use $K_{Vj}$. For positive integers $s$ let $\chi_s([r])=\exp(i\pi s r/T)$. In the expansion of $\log K_{Vj}$ at large positive real rapidity the coefficient of $\exp(-s\theta)$ is zero for even $s$. For odd $s$ it is
$$
 \frac{4 i^s}{s}\sin(\pi s z/T)\ \operatorname{Im}\chi_s(N_{Vj}).
$$
Indeed each ratio in (1) gives $-4i^s\cos(\pi s(r+z)/T)/s$ at odd $s$. Reflection cancels the real part of $\chi_s(N_{Vj})$. The row is zero for odd $s$ off the roots of $\det L$, since then $1+\chi_s([T])=0$ and $L$ is invertible. At a root it is nonzero. All off-diagonal edge factors and $[d_i]_c$ evaluate to nonzero numbers since $c/T$ is irrational. The tridiagonal matrix has nullity one with both end components of its left and right null vectors nonzero, by successive elimination. Its adjugate has nonzero endpoint diagonal. The prefactor $(1+[T])/\det L$ in its polynomial form has no zero there. Also $z/T$ is irrational. Thus the coefficient at $V$ is nonzero for every odd $s$ in B,C and every $s=\pm 1\bmod 6$ in F,G.

A word evaluated on this row contributes its $V$ polynomial, since $L N$ vanishes on these spins. Use the probe first, so a constituent shifted by $u$ changes the coefficient by $\chi_s([u])$. Taking successive odd spins separates distinct cosets modulo $T$ by a Vandermonde system in $\exp(2\pi i u/T)$ for B,C. In F,G work separately on the progressions $1,5\bmod 6$ and use $\exp(6\pi i u/T)$ for distinct cosets modulo $T/3$. The two evaluations within each coset are the distinct roots of $1-X+X^2$. The integral cyclic quotients are torsion free. Equality of the full first-probe amplitudes therefore holds exactly when the two shift classes agree. The converse uses the common limit 1 at large rapidity and analytic continuation. [probe.py](../soliton_bootstrap_scripts/cartan/probe.py) tests this spin calculation and its support through 40 at $\sqrt{17},\sqrt{23}$ in each of the 40 diagram realizations. [Results](../soliton_bootstrap_scripts/cartan/probe.py).

## An application to the two orientations of a 27

In this paragraph alone call the 79 $U$, the 27 $V$, and put $b_0=3w+1/2$, $s=1/2$. Then $U=D_{b_0/2}V$ and $2b_0+s=T$. Align the two excited outputs at the *same* affine parameter by holding the $V$ constituent of the original triangle fixed and translating $U$ by $rs$. Before returning to the rest frame their classes are
$$
 E_r^+=[b_0/2-rs]U+[b_0-T]V,\qquad E_r^-=\text{reflection of }E_r^+.
$$
Both have affine output $V[0]$ if the original pole has the ground image and is transported along the period. With $S_r=\sum_{j=0}^{r-1}[js]$,
$$
 E_r^+-E_r^-=\big([b_0/2-rs]+[-b_0/2]\big) S_r (1-[s])U .
$$
Thus the ratio through any spectator $J$ is explicitly a product of $2r$ first-singlet factors $K_{UJ}(t+u-\delta_U)$ with $u$ the displayed translates including multiplicity. The formula is algebraic in all $r$ and applies as a pole statement only at physical levels. Comparing after a further integer shift of one output changes the difference by the corresponding $V$-period term and translated singlet factors. This distinction is essential at the first level.

Indeed at $r=1$ the rest frames add $+1/2,-1/2$ respectively. The two classes are then identical by $[T]=-1$. The two absolute output parameters also coincide. Equivalently
$$
 E_V V=D_{(b_0+1/2)/2} E_U U,
$$
where $E_i$ denotes the centered first-singlet operator of [periods.md](transpose.md). To check it expand $U$ into two $V$ variables and use $2b_0+1/2=T$. This recovers the previously observed product identity through **every** spectator from a single additive relation. At higher levels the aligned-frame ratio should not be used for a rest-frame comparison without reintroducing the absolute shifts. The earlier spin-five test distinguishes the higher orientations. The last lines of [probe.py](../soliton_bootstrap_scripts/cartan/probe.py) check the decompositions and first-level identity directly. The first exploratory moments.py retained the even-spin cosine sum before the numerator-denominator subtraction and compared reflected words before imposing annihilation. Both tests were corrected in probe.py.
