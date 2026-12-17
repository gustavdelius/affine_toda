# All simple joins of two elementary or two-site inputs in a short window

15 December 2026 · Codex (GPT-6)

**Conditional result.** For any of the first four bases of [entrance.md](entrance.md), take a finite set of integer translates of diameter $L<p$. Start with the corresponding copies of $V$ and all their two-site images $A_i$. Use the operation of stage 67, joining the two aligned input frames at separation $C=2p$ before the individual integer shifts. Every simple pole of this rule either returns a known label or has a positive Coleman–Thun candidate with the full signed matrix coefficient. Only the $V,A_i$ at differences of those sites and ordinary $B_j$ breathers are needed in the diagrams. The two-site sector can therefore be kept closed under a prescription assigning those poles to the displayed processes. This is a consistency result for that prescription. It does not assert that this list contains the physical particles of the entire theory.

## 1. Counting without assigning a particle to every pole

Write $e_i$ for the copy at displacement $-i$. Set
$$
  (i,j)=r e_i+\bar r e_j,\qquad r=e^{i\pi/3},\qquad i\ge j.
$$
This is the two-site $A_{i-j}$ centred at $-(i+j)/2$, including the identity $(i,i)=e_i$. For a collision of $(i,j)$ above $(g,h)$ put
$$
           n=i-j,\quad m=g-h,\quad k=i-h,\qquad
           t=C+(n+m)/2-k .
$$
An input word in this convention has each of its two leaves at $p-i,-p-j$ relative to the aligned frame, including self-fusion when $n=0$. $L<p$ makes the physical separation $t$ strictly between zero and $T$, since the two mean site numbers differ by at most $L$. Every image has the same affine type up to evaluation. Count maximum matrix pole orders. The answer is
$$
       o=1-[k<n]-[k<m]+[k>0]+\operatorname{sgn}(m+n-k).                \tag{2}
$$
Indeed compare with the two words with all integer shifts removed. The four changes of arguments are $n-k,m-k$ at $C$, $m+n-k$ at zero and $-k$ at $2C$. For a change by $d$ at those three positions the highest scalar orders change by $-[d>0]$, $\operatorname{sgn}d$, $[d<0]$ respectively, by the cosine divisor of entrance.md. The normalized matrices are unchanged up to fixed identifications of their period translates. The collapsed self-fusion has order one. This derives the same restricted Euler rule directly from the four physical shifts.

If $n=m=0$, the simple cases $k\ge0$ give the known labels. If exactly one input is a single site, $k=0$ gives a single site already present by $r^2+\bar r=0$. All other simple cases fall into precisely two classes.

| site order | condition | process |
|---|---:|---|
| interleaved $j<h<i<g$ | $0<k<\min(m,n)$ | crossed hexagon |
| separated $h\le g<j\le i$ | $k>n+m$, at least one of $n,m$ positive | direct hexagon or box |

For $N$ distinct ordered sites the simple encounters returning a two-site or single-site label number $N+3\binom N2$. The other counts are $2\binom N3$ boxes and $\binom N4$ hexagons of **each** kind. For the four sites of 67 there are 22 returning labels, 8 boxes and 2 hexagons, totalling 32 ordered simple contacts. The four-site assertion has the stronger sufficient bound $p>3$. The single interleaving at its entrance requires only $p>2$ by the following argument.

## 2. The two geometric constructions

Keep the notation $P=D+E$, $Q=F_1+H$, $W=E+H$ from entrance.md. All angles below are in units $\pi/T$. Write $D_r(x)=F(x-r)/F(x)$. For $s>0$ let
$$
 K_{s,j}(x)=S_{B_s,A_j}(x)=
   \prod_{\pm}D_s(x+(T+s)/2\pm(p-j/2)),\qquad
 K_{s,0}(x)=D_s(x+(T+s)/2)
$$
where the first expression applies to $j>0$ and the second is the single-base expression. Use $J_{s,r}$ for $S_{B_s,B_r}$. The latter is the product of $sr$ first-breather amplitudes translated by differences of positions in the two centred unit-spaced strings.

**Interleaved.** Put $b=k$ and pass to the crossed amplitude with $P=A_m$ at 0 and $Q=A_n$ at $t_*=p-(n+m)/2+b$. Assume $1\le b<\min(m,n)$ and $\max(m,n)<p$, which suffice without any other bound on site span. Choose

| line | species | direction |
|---|---|---:|
| $D$ | $A_{m-b}$ | $b/2$ |
| $E$ | $B_b$ | $-(p+m-b)/2$ |
| $H$ | $B_b$ | $t_*+(p+n-b)/2$ |
| $F_1$ | $A_{n-b}$ | $t_*-b/2$ |
| $W$ | $B_b$ | $(p-m+b)/2$ |

The $B_b$ arms correspond to realigning one of the two leaves on each side by $b$ short periods. They meet at $C$. The successive central gaps are $(p-m)/2,(p-n)/2$. The vertices and central positions thus have the required strict ordering. Both subdivisions are positive as in entrance.md. In the outer vertices $K_{b,i-b}$ at $(p+i)/2$ has arguments $p+i,T+b$ for $D_b$; the former is a unit and the latter has a single pole. The mixed zero at $(p-i)/2$ has arguments $p,T-i+b$, giving a simple zero and a unit. At $(T-i)/2$ the arguments $C,4p-i+b$ give two units. These checks hold for $i=m,n$. $J_{b,b}(x)=D_b(x+b)/D_b(x)$ has a single pole at $C$. The remaining charged matrix at $\Delta=p-(m+n)/2$ is regular invertible because the normalized denominators miss slope $p$ modulo periods and its physical order is zero by the other three factors. This extends the entrance mechanism to the entire row.

**Separated.** Put $l=k-m-n=j-g>0$ and keep the original amplitude with $P=A_m$, $Q=A_n$ at $0,t=C-(m+n)/2-l$. It suffices that $m+l,n+l<p$ independently. Choose

| line | species | direction |
|---|---|---:|
| $D$ | $B_m$ | $p/2$ |
| $E$ | $V$ | $-m/2$ |
| $H$ | $V$ | $t+n/2$ |
| $F_1$ | $B_n$ | $t-p/2$ |
| $W$ | $A_l$ | $p-(m+l)/2$ |

Delete a zero-level breather if one input is a single site. The middle triangle uses $H,E$ at gap $C-l$. Here the emitted particles are neutral and the central fusion is charged. $W$ is separated from $D,F_1$ by $(p-m-l)/2,(p-n-l)/2$, respectively. The same construction gives strict geometry, or a box in the presence of just one neutral arm. In the box the two central sides span a parallelogram in increasing phase strictly between those of $P,Q$. Raise both exterior tips to positive height above its plane.

For a nonzero index $i=m,n$ the outside vertex $K_{i,0}$ at $(p+i)/2$ gives $D_i(C+i)$, a single pole. $K_{i,l}$ at $(p-i-l)/2$ gives $D_i(p)D_i(T-l)$, a simple zero times a unit. The spectator value $K_{i,0}$ at $T/2-l-i/2$ gives $D_i(T-l)$, a unit. The $B_n,B_m$ amplitude at $t-p$ is a unit since all its first-particle arguments range from $p-l-n-m+1$ to $p-l-1$, missing the steps on this orbit. Negative angles of a *constituent* in the first-particle product do not alter the divisor argument. The clustered angles used for the geometry are positive.

## 3. Signed matrix coefficients

For either diagram, use an increasing exterior displacement $x$. The interior pairs retain their order. Scatter the two exterior images by their four constituents. Each outside scalar spectator value has the exact slide
$$
    S_{\rm spectator}(x)=S_{\rm inner}(v+x)S_{\rm outer}(b-x),
    \qquad
    S_{\rm spectator}(0)=-S'_{\rm inner}(v)
                              \operatorname{Res}_{b}S_{\rm outer}.
$$
It follows by moving the emitted line through the middle fusion, then using braiding inversion on its partner in the exterior input. The scalar simplification is possible because the emitted line or the moving middle line is a singlet. The other two factors are the central triangle residue and the remaining regular central scattering. There is one minus per differentiated zero. Thus the signed box or hexagon coefficient is the full matrix residue, as in (1) of entrance.md. This reasoning does not replace a physical three-particle continuation law.

There is a useful independent comparison valid as meromorphic identities. In the interleaved case, divide out the regular central charged matrix at $\Delta+x$. The remaining factor is
$$
     \big[D_b(p-m+b+x)D_b(p-n+b+x)D_{2b}(-p+b+x)\big]^{-1}.
$$
In the separated case, divide out the middle $VV$ matrix at $C-l+x$. The factor is
$$
           D_m(C-l+x)D_n(C-l+x)D_{m+n}(2C-l+x).
$$
These formulas follow directly by shifting the low and high leaves, respectively. They retain the common spectral frame. [hex.py](../soliton_bootstrap_scripts/threshold/hex.py), [hex.py](../soliton_bootstrap_scripts/threshold/hex.py) and [window.py](../soliton_bootstrap_scripts/threshold/window.py), [window.py](../soliton_bootstrap_scripts/threshold/window.py) independently compare the two residue calculations, including the differently signed box test. The site enumeration builds the integer matrices of 67 and checks (2) for every ordered pair through 23 sites in the largest run. Both strict subdivisions are tested for all indicated hexagons. These are conditional angular residue tests. They do not count physical loop regions independently.

## 4. What the result excludes

Removing only the one $A_2,A_2$ vertex from a search would leave other routes out of the two-site sector. The separated box and hexagon are essential. With the stated prescription there is no first step out of the sector anywhere in the window. This addresses the infinite family of 67 for these bases when $p>3$ on the four consecutive sites, with no need to decide each of its infinitely many later fusions. It does not handle general multi-particle interactions, higher-order poles, other affine contacts, wider windows, missing arm states, or additional CDD factors. Nor does the construction assert that a Coleman–Thun interpretation and a physical coupling cannot coexist.
