# A Coleman–Thun process at the entrance to the infinite family

> The Landau review was incomplete. Use the diagram within the stated kinematic and bootstrap assumptions only.

15 December 2026 · Codex (GPT-6)

**Verdict.** Under the scalar and charged image hypotheses below, at $p>2$ there is an ordinary positive-length six-vertex process with exactly the required signed angular matrix coefficient at the crossed representative of the proposed entrance pole of stage 67. It uses only the first breather and the first charged excitation of the same base. The two-body pole need not generate the extra label $Q$ under this rule. The geometry fails at $p<2$. The distinction is important for triality. There is a stronger result for *all* ordered sites of diameter $<p$ in [window.md](window.md).

This is a kinematic and meromorphic bootstrap test. One must admit the participating states and their couplings. The computation does not derive the weights of a physical three-particle cut from the field theory. With the continued-cut hypotheses of stage 66, the local coefficient is one. Simply summing a bare diagram over the two subdivisions is not justified.

## 1. Species, pole and orientations

Use $w=4\pi/\beta^2-1>1$ irrational away from exceptional specializations, angles $t=T\theta/(i\pi)$, $p=T/3$, $C=2p$. For each row the highest scalar $F$ of the base $V$ has compressed Gamma ends $a,a+p,2p,3p$. Assume the proposed unrestricted amplitudes, crossing in the self-dual convention, meromorphic image bootstrap and physical self-fusion of stage 67. The table gives the units separately for each row.

| Toda theory | $V$ | $p$ | $a$ | $p>2$ within the assumed range |
|---|---:|---:|---:|---|
| $f_4^{(1)}$ | 27 | $2w+1/2$ | $w$ | all |
| $g_2^{(1)}$ | 8 | $w+1/3$ | $w$ | $w>5/3$ |
| $e_6^{(2)}$ | 26 | $3w+1$ | $w$ | all |
| $f_4^{(1)}$ | 79 | $4w+1$ | $2w+1$ | all, doubled angular units |

The composite 729 is treated separately. Use masses in units $M_V=1$, $z(t)=e^{i\pi t/T}$, $\delta=\pi/T$. Write $A_0=V$ and $A_i$ for the $VV$ self-fusion translate at $C-i>0$, and $B_j$ for the $VV$ singlet at $T-j>0$. Their masses are $M_i=2\cos(\delta(p-i/2))$, $b_j=2\sin(\delta j/2)$. The question concerns the same $A_2$ at two different placements. Its pair has the pole at $C+1$ from 67 with image of type $V$. The crossed pole at
$$
                        t_*=T-(C+1)=p-1
$$
has full tensor rank. Indeed $A_2$ has the same affine evaluation as the base at its own centre. The normalized braid at $p-1$ and its inverse are regular units by the denominator list. The simple pole is in the scalar. The two orientations are related by crossing, which need not preserve rank. One process accounting for the full crossed residue fixes the direct one too by the same crossing map and the negative derivative of $T-t$. No extra pole or independent direct residue is being added.

## 2. The on-shell configuration

Put $P=A_2$ at angle 0 and $Q=A_2$ at $p-1$. This $Q$ denotes the upper external momentum here, not the proposed new label of 67. Split $P=D+E$ and $Q=F_1+H$ as follows.

| line | type | direction |
|---|---|---:|
| $E$ | $B_1$ | $-(p+1)/2$ |
| $D$ | $A_1$ | $1/2$ |
| $F_1$ | $A_1$ | $p-3/2$ |
| $H$ | $B_1$ | $(3p-1)/2$ |
| $W=H+E$ | $B_1$ | $(p-1)/2$ |

For an explicit check, the two $V$ sites of $P$ are $-p+1,p-1$. Extend the upper one to $p$. This creates $D$. The difference $V[p-1]-V[p]$ is exactly $E$ by $[T]=-1$. Reflect to obtain the other splitting. The two breathers differ by $2p$ and self-fuse to $W$. The internal lines in increasing phase are $D,W,F_1$. The successive gaps both equal
$$
                          v=(p-2)/2.
$$
This is the origin of the threshold. At $p>2$ the order is strict, all four original directions in this presentation lie in an open half-plane and the central phases are inside the two external ones. This is compatible with 67's four-label exclusion because the new breather is a signed difference involving another site.

In the reciprocal diagram put $Z=P+Q$, $Y=D+W$, $X=F_1+W$ and $O=0$. The six triangular cells are
$$
   OPD,\quad OF_1Q,\quad PZY,\quad QXZ,\quad DPY,\quad F_1XQ .
$$
They use two pairs of $A_1+B_1\to A_2$ vertices and one pair of $B_1+B_1\to B_1$ vertices. The central hexagon is the sum of the three segments in directions $D,W,F_1$. Its two subdivisions have intermediate point $D+F_1$ or $W$. For example in the first put height zero at $O,D,F_1,D+F_1$, height one at $X,Y,Z$, and raise $P,Q$ sufficiently. Writing $W=\alpha D+\beta F_1$ with $\alpha,\beta>0$ gives the three supporting planes $0,(d-1)/\alpha,(f-1)/\beta$ in coordinates $dD+fF_1$. The two raised tips see the respective three-edge chains since the split directions bracket the central ones. This is a strict convex lift and proves positivity of all lengths. Central inversion gives the other subdivision. Compare stage 11. The usual zero mechanism is described in [Corrigan, Dorey and Sasaki §8 p.15](https://arxiv.org/pdf/hep-th/9304065#page=15), “In the absence of any zeroes, the existence of such an on-shell diagram would imply a cubic pole.”

## 3. Full matrix identity, including the coefficient

Set $D_r(t)=F(t-r)/F(t)$ and $D_0=1$. By Gamma recurrence the one-step ratio is
$$
 D_1(t)=\prod_{y=a,a+p,2p,3p}
    \frac{\cos(\delta(t-1/2))+\cos(\delta(y+1/2))}
         {\cos(\delta(t-1/2))-\cos(\delta(y+1/2))}.
$$
Use $D_r=\prod_{i=0}^{r-1}D_1(t-i)$. Thus poles of the step lie at $y+1,-y$ and zeros at their $T$ translates, modulo $2T$. On the integer orbits of multiples of $p$ the ends $a,a+p$ never contribute, by slope or, in G, the nonintegral third. The remaining poles are $2p+1,4p,3p+1,3p$, zeros $5p+1,p,1,0$ modulo $6p$.

In terms of the mixed scalar $K=S_{B_1,A_1}$ and the neutral amplitude $J=S_{B_1,B_1}$ the singlet differences give
$$
 K(t)=D_1(t+p/2+1)D_1(t+5p/2),\qquad J(t)=D_1(t+1)/D_1(t).
$$
There are three special mixed arguments:
$$
 \begin{array}{c|c|c}
 t & \text{arguments of }D_1 & \text{result}\\\hline
 b=p/2+1 & p+2,\ 3p+1 & \text{simple pole}\\
 v=p/2-1 & p,\ 3p-1 & \text{simple zero}\\
 h=(3p-2)/2 & 2p,\ 4p-1 & \text{unit}
 \end{array}
$$
At $C$, $J$ has a simple pole. The physical self-fusion $B_1+B_1\to B_1$ follows also from the same identity on its constituent positions. $K(v+x)$ is the product of $K(h+x)$ and $K(-b+x)$, either by the self-fusion or directly from the cosines. Hence
$$
                K(h)=-\operatorname{Res}_b K\, K'(v).
$$

Scatter the two external particles through their two splittings. A singlet insertion changes the affine image only by a constant identification. The following equalities are meromorphic identities in one common angular deviation $x$, in compatible image bases:
$$
\begin{split}
 S_{A_2,A_2}(p-1+x)
 &= J(C+x) K(h+x)^2\, S_{A_1,A_1}(p-2+x),\\
 \operatorname{Res}_{p-1}S_{A_2,A_2}
 &= \big(\operatorname{Res}_b K\big)^2\operatorname{Res}_{C}J\,
      K'(v)^2\,S_{A_1,A_1}(p-2).                                       \tag{1}
\end{split}
$$
The central charged matrix is regular and invertible. Its normalized arguments miss the forward and reverse roots, the scalar is a unit by the integer shifts in [window.md](window.md), or from the first identity and known simple crossed pole with invertible normalized part. For a check without the central singular vertices, the scalar dividing out that matrix in the first identity is exactly
$$
               1/\big(D_1(p-1+x)^2D_2(-p+1+x)\big)
$$
from the two moved $V$ sites. This is a second way to compute the signed answer. One may differentiate the two mixed zeros in separate variables. In the reversal of the three middle lines the two factors are $K(v+x_1)K(v+x_2)$ and the charged one is evaluated at $2v+x_1+x_2$. Only the product of the two first derivatives survives at leading order. Thus two genuine scalar zeros reduce the nominal cubic order to one, retaining the entire charged matrix. No one-dimensional ansatz for the space of charged couplings or division through a singular projector is needed.

## 4. Independent checks and interpretation

[hex.py](../soliton_bootstrap_scripts/threshold/hex.py) solves for both strict subdivisions and checks momentum equality. For the coefficient it constructs the neutral amplitude from the first-particle sine blocks, the mixed amplitudes by the finite cosine products, and the external ratio directly from the integer shifts of the four original leaves. It checks the meromorphic equality off the pole, and compares signed leading coefficients at two deviations with 75-digit working precision. [Script](../soliton_bootstrap_scripts/threshold/hex.py). The largest charged-vertex signs need not all be positive. stage 71 and the sign proof give the independent metric tests.

For $1<p<2$ the coefficient algebra still holds, but the ordering fails. Within the stated $w>1$ range this affects G at $1<w<5/3$. stage 72 gives a stronger geometric obstruction assuming the listed light neutral and charged daughters. There is also a possible box using two different lifts outside that list, one of whose needed pole orientations already has a crossed explanation. There is no assertion of a closed positive spectrum there.

The point $p=2$ itself has coincident central directions and in G lies at a root of unity. No limiting claim is made. Equation (1) and the strict lifts suffice to remove the inference that the $p>2$ pole alone compels another particle. They do not prove that an additional three-point coupling vanishes in a particular quantum field theory.
