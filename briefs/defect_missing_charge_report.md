# Report: do integrable defects reach the missing topological charges? Steps 1–2 (species 2 of $a_3^{(1)}$)

**Header.** Written 2026-12-17 by Claude Opus 5.5 (`claude-opus-5-5`), High effort, as the worker of `briefs/defect_missing_charge.md`. Worked from commit `5803883` (branch `claude/defect-missing-charge-brief`, PR #79). The scripts are in `referee_scratch/defect_missing_charge/`, which is git-ignored, so they are copied to `briefs/defect_missing_charge_scripts/`. Every check was written from the book's definitions; the book's scripts were not imported. All runs took under two minutes and under 1 GiB of memory, with the limits the brief asks for.

**Outcome of step 2, which decides the run: tunnelling.** The defect is not blind to the missing charges. Every classically forbidden entry of the species-2 transmission matrix joins a reached charge to a missing one, and none vanishes. Relative to the largest entry of its column, each such entry is exactly $e^{-\omega|\theta-\theta_d|}$ for every $\omega$, for real $\theta$, $\theta_d$ and $s$. At $\theta=\theta_d$ it has relative size 1. As the brief prescribes for this case, the run stops after step 2. Steps 3–5 are left to a fresh session at Extra effort, which resumes from this report and `briefs/defect_missing_charge_checkpoint.md`.

Notation. Indices of $V=\mathbb C^4$ are 1-based and taken mod 4. The weight $e_a+e_b$ of $\Lambda^2\mathbb C^4$ is written $\{a,b\}$. $X=e^{\omega(\theta-\theta_d-i\pi/2)}$ and $t_i=q^{-(N+s)_i}$, as in `eq-dt-tv`, with $q=-e^{-i\pi\omega}$. All couplings used are irrational: $\omega=\sqrt2$, $e/2$ and $\sqrt2+n$. The value 1.37 was used only to reproduce the book's constants $c_r$.

## Step 1: the transmission matrix of the $\mathbf 6$

Script: `step1_lam2_transmission.py` (8 PASS lines, about 40 s); helpers in `lam2_common.py`; output in `step1_output.txt`.

### Construction

**(1a) The fusion.** Let $V(\theta_1)\otimes V(\theta_2)$ carry the Part VI coproduct. Take the vector of weight $e_1+e_2$ that $e_1,e_2,e_3$ annihilate, and close it under $f_1,f_2,f_3$. This gives a six-dimensional space. It is invariant under $e_0$ and $f_0$, so it is a $U_q(a_3^{(1)})$-submodule, exactly when the left constituent is at $\theta-\frac{i\pi}4$ and the right one at $\theta+\frac{i\pi}4$; the residual is $2\times10^{-15}$. In the other order the residual is 0.65. The order agrees with `eq-dt-bootstrap` (shifts $(2m-r+1)/h$, $m=0$ leftmost) and with Robertson [`robertson2014b`, eq. (3.2)]. The relations of $U_q(a_3^{(1)})$ hold on this module. With the normalization "coefficient 1 on $v_a\otimes v_b$, $a<b$", the basis is
$$
\phi_{c,c+2}=v_c\otimes v_{c+2}+v_{c+2}\otimes v_c\ (c=1,2),\qquad
\phi_{c,c+1}=v_c\otimes v_{c+1}+e^{-i\pi\omega/2}\,v_{c+1}\otimes v_c\ (c=1,\dots,4).
$$
Here $\phi_{4,1}=v_4\otimes v_1+e^{-i\pi\omega/2}v_1\otimes v_4$ is $e^{-i\pi\omega/2}$ times the basis vector the code uses for the pair $\{1,4\}$. The basis depends only on $y_1/y_2$, not on $\theta$ (checked to $6\times10^{-16}$).

**(1b) The fused matrix and its closed form.** Let the two constituents cross the type-I$_-$ defect in turn, the right one first, each with $M_V$ of `eq-dt-tv`, and project onto the submodule. The block of total charge $Q$ is 6×6. In closed form, with $N=Q-\mathrm{wt}$ of the input:
$$
\begin{aligned}
M_{\Lambda^2}(\phi_{c,c+2}\otimes|N\rangle)={}&t_ct_{c+2}\,|N\rangle\phi_{c,c+2}
+Xe^{i\pi\omega/4}\big[t_{c+2}\,|N+e_c-e_{c-1}\rangle\phi_{c+2,c+3}+t_c\,|N+e_{c+2}-e_{c+1}\rangle\phi_{c,c+1}\big]\\
&+X^2\,|N+e_c+e_{c+2}-e_{c-1}-e_{c+1}\rangle\phi_{c-1,c+1},\\
M_{\Lambda^2}(\phi_{c,c+1}\otimes|N\rangle)={}&t_ct_{c+1}\,|N\rangle\phi_{c,c+1}
+Xe^{-i\pi\omega/4}\,t_{c+1}\,|N+e_c-e_{c-1}\rangle\phi_{c-1,c+1}
+X^2\,|N+e_{c+1}-e_{c-1}\rangle\phi_{c-1,c}.
\end{aligned}
$$
Derivation, by hand. Crossing in turn, $v_a\otimes v_b\otimes|N\rangle$ goes to four terms:
- $t_at_b\,|N\rangle v_av_b$;
- $X_lt_b\,|N+e_a-e_{a-1}\rangle v_{a-1}v_b$;
- $X_rt_a q^{\delta_{a,b-1}}\,|N+e_b-e_{b-1}\rangle v_av_{b-1}$;
- $X_lX_r\,|\cdots\rangle v_{a-1}v_{b-1}$.

Here $X_{l,r}=Xe^{\mp i\pi\omega/4}$. Collect these on the basis above. The one-hop term that would give $v_c\otimes v_c$ cancels, because the coefficient $e^{-i\pi\omega/2}=-qX_r/X_l$. The fused matrix intertwines $U_q(\mathfrak b^-)$ on complete sectors to $2\times10^{-15}$. It equals this closed form to $4\times10^{-15}$ on 456 sector blocks: 2 couplings; $s=0,\vec\lambda_1,\vec\lambda_2$ and a generic offset; real and complex $\theta$. Control: with the one-hop entries scaled by 1.1, the intertwining residual is 0.07.

So the $\mathbf 6$ is a "linear" multiplet for type I$_-$, like $V$ and unlike $\bar V$. Each entry is $X^k$ times a $q$-phase, where $k$ is the number of constituents that are moved by $\pi$:
- $k=0$: the diagonal;
- $k=1$: a **hop**, which lowers one index of the pair;
- $k=2$: the rotation $\pi$, which lowers both.

### Checks

**(1c) Uniqueness, by a direct solve.** Solve $T_{Q-\alpha_j}\Delta(f_j)=\Delta(f_j)T_Q$ on 43 sectors, with all 36 entries of every block unknown. The solution space is one-dimensional; the next singular value is 0.07 of the largest. It equals the closed form to $10^{-13}$ at $\omega=\sqrt2$ with a generic $s$, and at $\omega=e/2$ with $s=0$. This is numerical evidence for uniqueness, not a proof. The proof of `prp-an-transmission`, item 3, uses the line structure of $\Omega_j$ on $V$ and $\bar V$, and I have not extended it to $\Lambda^2$.

**(1d) Type I$_+$.** As a check of my $U_q(\mathfrak b^+)$ machinery, `eq-dt-tplus` intertwines to $10^{-15}$, and a direct solve reproduces it to $8\times10^{-15}$. For $\Lambda^2$:
- The direct $U_q(\mathfrak b^+)$ solve has nullity 1 on 43 sectors.
- It equals the fusion of two `eq-dt-tplus` matrices to $8\times10^{-14}$. Here $\Lambda^2\bar V$ sits in $\bar V(\theta+\frac{i\pi}4)\otimes\bar V(\theta-\frac{i\pi}4)$, the reverse order. The fused matrix is mapped to the $\Lambda^2V$ basis by the unique isomorphism.
- Each block has 20 nonzero entries, with moduli $1$, $|X_+|$ and $|X_+|^2$: the diagonal, one-index **raises**, and the rotation $\pi$.

The raises arise because a constituent hop $-e_i\to-e_{i-1}$ of $\bar V$ raises an index of the complementary pair. The type-I$_+$ matrix of $\Lambda^2V$ is therefore linear too, as the fusion of the linear $\bar V$ matrices.

**(1e) Triangle relation.** I computed the Part VI R-checks myself, as the unique intertwiners of $A(\theta_1)\otimes B(\theta_2)$ (all nodes, unique in each case). With them, `eq-triangle-braid` holds for $\Lambda^2\Lambda^2$, $\Lambda^2V$ and $V\Lambda^2$, type I$_-$, on all sectors with $|N|^2\le4$, to $9\times10^{-16}$, at $\omega=\sqrt2$ and $e/2$. Control: with the hop entries scaled by 1.1, the residual is 0.05. I did not check the triangle relation for type I$_+$.

**(1f) Crossing of the matrix part.** The dual of $\Lambda^2V(\theta)$ is $\Lambda^2V(\theta+i\pi)$, with a unique conjugation $C$. $C$ maps $\phi_S$ to a multiple of $\phi_{\bar S}$, where $\bar S$ is the complementary pair. In the index form of `eq-dt-crossing`,
$$
(M_{\Lambda^2})_{SN}^{N'S'}(\theta)=c_{\Lambda^2}(\theta)\,\big[C^{-1}M_{\Lambda^2}(\theta-i\pi)^{-1}C\big]_{N\bar S'}^{\bar SN'},\qquad c_{\Lambda^2}(\theta)=1+q^2X^4 .
$$
Entrywise the residual is $8\times10^{-16}$. The fit $a+b_1X^4+b_2X^8$ at five rapidities gives $a=1$, $b_1=q^2$ and $b_2=0$, each to $4\times10^{-15}$. The result does not depend on $s$ (to $8\times10^{-16}$), as for $c_{\rm I}$ and $c_{\rm II}$ in the book.

**(1g) The scalar factor.** I wrote my own implementation of `eq-dt-g`, with Richardson extrapolation of the $1/K$ and $1/K^2$ tail. It reproduces the book's constants: $c_3=0.39329$ and $c_2=0.39831$ at $\omega=1.37$, against 0.3933 and 0.3983. At the generic couplings, $c_3=0.3821$ ($\omega=\sqrt2$) and $0.3961$ ($e/2$). I fixed $c_3$ there by crossing (II); crossing (I) then holds to $10^{-8}$. The bootstrap scalar
$$
g_{\Lambda^2}(\theta)=g\big(\theta-\tfrac{i\pi}4\big)\,g\big(\theta+\tfrac{i\pi}4\big)
$$
is exact, with ratio 1, because $M_{\Lambda^2}$ is by construction the fused product. It satisfies
$$
g_{\Lambda^2}(\theta)\,g_{\Lambda^2}(\theta-i\pi)\,\big(1+q^2X^4\big)=1
$$
to $2\times10^{-8}$, at four complex rapidities and both couplings. This is the scalar crossing relation implied by (1f) with $a=1$. So $g_{\Lambda^2}\,M_{\Lambda^2}$ satisfies crossing.

Preparation for step 3, nothing more. $g_{\Lambda^2}$ has a simple pole at $\theta_d-\frac{i\pi}{4\omega}$, confirmed by $1/\varepsilon$ scaling. It comes from $\Gamma(a_0-z)$ in the factor $g(\theta-\frac{i\pi}4)$, where $z=a_0$; this confirms the position given in the brief and in `cz2009a` (6.13). The candidate pole at $\theta_d-\frac{i\pi}2-\frac{i\pi}{4\omega}$, from $g(\theta+\frac{i\pi}4)$, is cancelled there by a simple zero of $g(\theta-\frac{i\pi}4)$, at $z=a_0+\omega$. I did not compute the residue.

## Step 2: which charges are reached

Script: `step2_reached_missing.py` (7 PASS lines, about 20 s); output in `step2_output.txt`.

### The reached and the missing charges

**(2a)** I derived the classical charges without assuming the labelling. Write the species-2 soliton as $\tau_j=1+i^{2j}E$, $E=e^{x+i\operatorname{Im}\xi}$. Continue $\ln\tau_j$ along real $x$ by unwrapping the phase, and form $-\frac1{2\pi}\sum_j\alpha_j\,\Delta\arg\tau_j$. For 721 values of $\operatorname{Im}\xi$ this gives only two charges:
- $\{1,3\}$ and $\{2,4\}$, that is $\pm\frac12(\alpha_1+\alpha_3)$ after projection.

The formula in the proof of `prp-stored-charge` gives the same set. So does the orbit of $\{1,3\}$ under the rotation $e_i\to e_{i-1}$ of `eq-dt-tv`. The **missing** charges are the four cyclically adjacent pairs:
- $\{1,2\}$, $\{2,3\}$, $\{3,4\}$, $\{1,4\}$.

This partition is fixed by the cyclic order of the affine diagram. Every diagram automorphism (rotation or reflection) preserves it, so the identification of classical and quantum weights cannot move it.

### The entries

**(2b)** I read the entries off exactly, as single products rather than by least squares, on 516 sector blocks (2 couplings, 3 offsets, real and complex $\theta$). The nonzero entries are exactly:

| entry | modulus | what it does |
|---|---|---|
| diagonal | 1 | charge kept |
| rotation $\pi$ | $\lvert X\rvert^2$ | $\{1,3\}\leftrightarrow\{2,4\}$; $\{1,2\}\to\{1,4\}\to\{3,4\}\to\{2,3\}\to\{1,2\}$ |
| hop | $\lvert X\rvert$ | reached $\to$ missing: $\{1,3\}\to\{1,2\},\{3,4\}$; $\{2,4\}\to\{1,4\},\{2,3\}$ |
| hop | $\lvert X\rvert$ | missing $\to$ reached: $\{1,2\}\to\{2,4\}$; $\{2,3\}\to\{1,3\}$; $\{3,4\}\to\{2,4\}$; $\{1,4\}\to\{1,3\}$ |

These moduli hold for real $\omega$, $\theta_d$ and $s$, where the $t_i$ and the phases $e^{\pm i\pi\omega/4}$ are unimodular; for complex $\theta$, $|X|=e^{\omega(\operatorname{Re}\theta-\theta_d)}$. The structure is the same in every sector. In words:
- **No entry vanishes identically.** The defect is not blind to the missing charges.
- **The classically allowed entries** (diagonal and $\pi$) stay within a $\pi$-orbit, as `prp-stored-charge` requires for $a=h/2$.
- **Every classically forbidden entry is a hop**, and every hop changes the parity of the separation of the pair. So each hop joins the reached orbit to the missing one.
- **Asymmetry.** A reached charge has two hops, one per constituent. A missing charge has only one: the other would put both constituents on the same weight, and its two contributions cancel.

The pattern reflects the constituents. A hop is one constituent rotated by $\pi$ while the other is not. The two constituents carry the same $|X|$, so they switch together classically.

### Size as $\omega\to\infty$

**(2c)** At fixed real $\theta\ne\theta_d$, relative to the largest entry of its column:
$$
\frac{|\text{hop}|}{\max|\text{column}|}=\frac{|X|}{\max(1,|X|^2)}=e^{-\omega|\theta-\theta_d|}.
$$
This holds exactly, not only asymptotically. I fitted $\ln(\text{ratio})$ against $\omega\in\{2,3,5,8,13,20,30\}+\sqrt2-1$ at $\theta-\theta_d=-0.8,-0.3,0.25,0.6$. The fit gives $S=|\theta-\theta_d|$ to 12 digits, with residuals at most $4\times10^{-15}$, for both $\{1,3\}\to\{1,2\}$ and $\{1,2\}\to\{2,4\}$. Each entry is a single product, so there is no cancellation, and double precision suffices up to $\omega=30$; `mpmath` was not needed. So
$$
S(\theta-\theta_d)=|\theta-\theta_d| .
$$
At $\theta=\theta_d$ the ratio is 1 for every $\omega$: there is no suppression at all. The window of order-one tunnelling has width $\Delta\theta\sim1/\omega$ around $\theta_d$. This is the same phenomenon as the forbidden entries of $M_{\bar V}$ (`prp-an-transmission`, item 5), but here it crosses between $\pi$-orbits. The classical limit agrees with `prp-stored-charge`. For $\theta<\theta_d$ the diagonal dominates ($k=0$). For $\theta>\theta_d$ the rotation $\pi$ dominates ($k=1$), which for $a=h/2$ is the rule "$k=1$ for $\theta>\theta_d$" of item 3.

**An observation, with the non-unitarity caveat of `sec-transmission-semiclassics`.** For a reached input, the squared moduli of its column are $1:|X|^2:|X|^2:|X|^4=(1+|X|^2)^2$ expanded: each constituent hops independently with weight $|X|^2/(1+|X|^2)$. The share of the two hops is $2|X|^2/(1+|X|^2)^2$, which is $\frac12$ at $\theta=\theta_d$. This ratio compares entries; it is not a probability.

**(2d) The same rates without fusion.** From the direct solve at $\omega=3.414$ and $5.414$, $\theta-\theta_d=-0.35$, $\ln(\text{ratio})+\omega|\theta-\theta_d|$ is at most $1.5\times10^{-13}$ for both kinds of hop.

**(2e) Type I$_+$.** From the direct solve at $\omega=\sqrt2$ and $5.414$, $\theta-\theta_d=-0.35$ and $+0.3$:
- the nonzero entries are only the diagonal, the rotation $\pi$ and the one-index raises;
- every raise joins the two orbits;
- reached $\to$ missing has relative size $e^{-\omega|\theta-\theta_d|}$, to $6\times10^{-14}$.

### Two caveats

**(2f) The sign of $q$.** At $-q$, with $X$ fixed (which requires $\mu\to-\mu$), the following are unchanged: the fusion, the intertwining property (to $7\times10^{-16}$), the zero pattern and every modulus. So step 2 does not test the sign of $q$, as the brief warned for even soliton number. The sign enters through crossing (1f), which I checked only at the physical $q$.

**Gauge.** The relative size of an entry depends on how the basis states are normalized. I used the normalization that `eq-dt-weyl` fixes for $\mathcal W$ and the fused basis above, as the book does in `prp-an-transmission`, item 5. Within these conventions $\mathcal W$ admits no further rescaling: to keep every $f_j$ coefficient equal to $\mu/y_d$, a rescaling $|N\rangle\to c_N|N\rangle$ must have $c$ constant. Any rescaling that does not depend on $\theta$ changes the ratios only by $\theta$-independent factors, so the rate $\omega$ in $e^{\omega(\theta-\theta_d)}$ is invariant.

Two things are not invariant:
- **The prefactor.** A gauge factor $e^{c\omega}$ would move the crossover of the hops away from $\theta_d$. The book's gauge is the one whose classical limit reproduces `prp-stored-charge`, with the switch at $\theta_d$.
- **Hop suppression in closed cycles.** Every closed cycle in a block that contains a hop contains an even number of hops. On the cycle hop–hop–$\pi$, the gauge invariant (hop)(hop)/($\pi$) has modulus 1. So, gauge-invariantly, two hops through a missing state are as large as one $\pi$-step.

The invariant content of step 2 is therefore twofold. First, the zero pattern: no hop entry vanishes. Second, the $\theta$-dependence $e^{\pm\omega(\theta-\theta_d)}$ of each hop relative to the diagonal and to $\pi$.

### Context: the bulk does the same

**(2g)** This bears on the verdicts below, and I offer it as context. With no defect, consider the bulk R-check of two species-2 solitons, $\Lambda^2V(\theta_1)\otimes\Lambda^2V(\theta_2)$: Part VI, unique, computed myself. It takes $\{1,3\}\{2,4\}$ to the missing pairs with nonzero amplitudes. Relative to the dominant output, which keeps the charges, these are suppressed as $e^{-k\omega\theta_{12}}$:

| output | $k$ |
|---|---|
| $\{1,4\}\{2,3\}$ (missing) | 1 |
| $\{1,3\}\{2,4\}$ exchanged | 2 |
| $\{1,2\}\{3,4\}$ (missing) | 3 |

The local slopes over $\omega=\sqrt2+4,\dots,10$, at $\theta_{12}=0.7$ and $0.4$, agree to $2\times10^{-3}$. That the bulk $S$-matrix mixes the whole multiplet is the standard non-diagonal structure of Hollowood's $S$-matrices; this check only measures the rates.

## Verdicts after step 2 (provisional; steps 3–5 not done)

**C2 (dynamical): confirmed for direct transmission, but the defect is not special.** A species-2 soliton with a reached charge comes out of a type-I defect, of either type, with a missing charge, and conversely. The amplitude has relative size $e^{-\omega|\theta-\theta_d|}$ in the book's normalization, and is of order one within $|\theta-\theta_d|\lesssim1/\omega$. Corrigan and Zambon foresaw this second alternative. In `cz2007`, Sec. 2, just before (2.23), they expected the quantum matrix to have either zeros or "severely suppressed matrix elements" representing tunnelling. For the $\mathbf 6$ the answer is the second. Two qualifications:
- The missing-charge states already belong to the quantum multiplet; this result presupposes them and does not generate them.
- Bulk scattering of two $\mathbf 6$'s connects reached and missing charges in the same way (2g).

So C2 holds, but it does not single out defects as the mechanism behind the missing states. Whether a defect resonance does (C1) is the question of steps 3–4.

**C3 (semiclassical): partly established.** The suppression is $e^{-\omega S}$ with $S=|\theta-\theta_d|$ exactly. Whether $\omega S$ is the action of a complex classical configuration that carries a missing charge is open; it is step 4. A lead for that step: a hop is one constituent of the fused pair rotated by $\pi$ and the other not. The constituents sit at $\theta\pm\frac{i\pi}4$, with delays $z_1(\theta\pm\frac{i\pi}4-\theta_d)$. A natural candidate is the complexified two-soliton configuration in which only one constituent's phase crosses a sector boundary. The bulk rates $k\theta_{12}$ of (2g) suggest that the same mechanism, counting constituent rotations, governs both cases. This is a suggestion, not checked.

**C1 (literal): not addressed.** It belongs to steps 3–4. I record only the pole: $g_{\Lambda^2}$ has a simple pole at $\theta_d-\frac{i\pi}{4\omega}$.

## Prior art

I read the passages the brief cites in the arXiv versions; these are not in the local Zotero library. Each quotation below is short and exact, with the rest paraphrased.

- **Corrigan–Zambon 2007** (`cz2007`, arXiv:0705.1066).
  - Introduction: they speculate that "defects may have something to do with the story".
  - Sec. 2, after (2.22): quantum matrices should have zeros or tunnelling entries (quoted under C2).
  - After (2.23): unstable defect states in a coupling window that excludes the classical limit "suggests that defects may be part of the explanation".
  - Conclusion, Sec. 9: they name the six-dimensional representation of $a_3$, the first case with four missing weights, as a first step.
- **Corrigan–Zambon 2009** (`cz2009a`, arXiv:0902.1307), Sec. 6, after (6.15): "Perhaps these phenomena are related." The book's corrections to their windows are unaffected here.
- **Bowcock–Corrigan–Zambon 2005** (`bcz2005`, hep-th/0506169), Sec. 4: the sine-Gordon pole at $\eta-\frac{i\pi}{2\gamma}$ is read as an unstable bound state, whose width vanishes classically. This is relevant to step 3.
- **Corrigan–Zambon 2011** (`cz2011`, arXiv:1012.4186), end of Sec. 4: truncation of their modules gives $S_{44},S_{\bar4\bar4},S_{4\bar4},S_{64},S_{6\bar4}$, and "$S_{66}$ is missing from the list".
- **Robertson 2014b** (`robertson2014b`, arXiv:1408.1960), eq. (3.5): gives the general fusion recipe for the transmission matrix of a species-2 soliton from that of species 1, with the fusing couplings $c_{(jk)}$. This is the method of step 1.
  - As far as I can see, he writes out no $a_3$ species-2 soliton matrix.
  - His new $a_3$ matrices (Sec. 4, appendices) are for a species-1 soliton through a fused "species 2" *defect*, a different object.
  - He cites McGhee only for the classical missing charges, and does not connect defects with them.
  - So the explicit closed form of (1b), its crossing scalar $1+q^2X^4$, and the reached/missing analysis appear to be new. The construction itself is his recipe, and that should be credited.
- **Citation search.** I searched INSPIRE for papers citing `cz2009a` (25), `cz2007` (52), `cz2011` (21) and `robertson2014b` (9). Their titles and abstracts show no paper on species-2 ($\Lambda^2$) transmission matrices of $a_r$ defects, or on defects and the missing charges. The list includes Doikou's $\mathfrak{gl}_N$ transmission matrices (1304.5901, 1308.1790, 1407.7777), Bristow–Bowcock, Penati–Polvara, Bajnok–Simon, Weston, and the theses of Craig and Bristow. I read abstracts only, not full texts. Corrigan's review (arXiv:1105.1103) uses "missing" only for type-II defects.
- **The editor's own papers.** An INSPIRE search for Delius with "defect" in the title returns nothing.
- **Delius–Gould–Zhang** (`dgz1996`) concerns twisted R-matrices, not defect transmission. I did not check it beyond its title and abstract.

## Statements proposed for the book

These are not book text. Each has a suggested status label and its evidence.

1. **The type-I$_-$ transmission matrix of species 2 of $a_3^{(1)}$** is $g_{\Lambda^2}M_{\Lambda^2}$, with the closed form of (1b) and $g_{\Lambda^2}(\theta)=g(\theta-\frac{i\pi}4)g(\theta+\frac{i\pi}4)$.
   - **[Numerical]** as it stands: intertwiner, uniqueness on a window, triangle relation, crossing; (1b), (1c), (1e)–(1g).
   - The intertwining property alone could be **[Theorem]**. A fused product of intertwiners, restricted to a submodule, is an intertwiner, and the closed form follows by the hand calculation above. Upgrade only if the editor writes out that argument.
   - Uniqueness and the triangle relation would need the arguments of `prp-an-transmission`, items 3–4, extended to $\Lambda^2$.
2. **Crossing for the $\mathbf 6$.** The conjugation is the complement map, and the crossing scalar of the matrix part is $c_{\Lambda^2}=1+q^2X^4$, independent of $s$. $g_{\Lambda^2}$ satisfies $g_{\Lambda^2}(\theta)g_{\Lambda^2}(\theta-i\pi)c_{\Lambda^2}(\theta)=1$. **[Numerical]**: (1f), (1g).
3. **Selection rule and tunnelling for the $\mathbf 6$**, a companion to `prp-an-transmission`, item 5.
   - In $M_{\Lambda^2}$ the classically forbidden entries are exactly the one-index hops.
   - They join the two reached charges $\{1,3\},\{2,4\}$ with the four missing ones.
   - None vanishes, and relative to the largest entry they are $e^{-\omega|\theta-\theta_d|}$ (book normalization), of order one at $\theta=\theta_d$. The same holds for type I$_+$ with raises.
   - Label: the same as item 1's closed form, since it is a reading of the formula. Checked numerically in (2b)–(2e).
4. **A sentence for `sec-missing-charges` or the defects outlook, with the gauge caveat.** "One-soliton transmission through a type-I defect connects the reached and the missing charges of the $\mathbf 6$ of $a_3^{(1)}$ only by tunnelling, suppressed as $e^{-\omega|\theta-\theta_d|}$; bulk scattering of two $\mathbf 6$'s connects them in the same way. Direct transmission therefore does not by itself provide a mechanism that generates the missing states." **[Numerical]**: (2c), (2g).

## For the session that does steps 3–5

- Reuse `lam2_common.py`, in particular:
  - `lam2_rep`, `T_lam2_closed` (in the step-1 script);
  - `solve_on_window`, `rcheck`, `g_scalar`, `fuse_blocks`.
- Import `T_lam2_closed` by copying it. Importing the step-1 script runs all its checks.
- The species-2 pole $\theta_P=\theta_d-\frac{i\pi}{4\omega}$ is simple in $g_{\Lambda^2}$, and comes from the left constituent's factor. At $\theta_P$ the left constituent sits at the species-1 pole $\theta_1-\theta_d=-\frac{i\pi}4-\frac{i\pi}{4\omega}$ of `eq-dt-pole`. There $M_V$ has rank $h-1$ per sector. So expect the residue of $M_{\Lambda^2}$ to be built from the residue of the left constituent's $M_V$, and check its rank in each $6\times6$ block.
- In step 4, compare the exponent $\omega|\theta-\theta_d|$, and the bulk rates $k\omega\theta_{12}$, with the actions of the complexified configurations.
