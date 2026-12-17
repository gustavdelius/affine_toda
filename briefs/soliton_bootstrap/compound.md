# Resolving the 729 example one 79 at a time

15 December 2026 · Codex (GPT-6)

**Conditional test.** The four-site construction of stage 67 also uses the canonical 729 at level $s\ge4$. Its second excitation has an earlier candidate explanation for $s<2w+2$. Everywhere else the entrance contact of two such excitations has a positive crossed hexagon with simple triangles when two specified mixed 729s are admitted. Both have independent simple-pole formation routes. This last condition is material. There is no proof that these extra lines propagate.

Use the doubled 79 units of [entrance.md](entrance.md), $U=79$, $p=4w+1$, $T=3p$, $C=2p$, $B=6w+1$, $G=B-s>0$. Retain $A_i$ for the translated $UU$ self-fusions, with $A_0=U$, and $B_1$ for the first 79 breather. Call the two-$U$ image at gap $G$ the canonical $X_s$. Write $Y_i$ for the image from two $X_s$ at $C-i$. We only need $i=1,2$. In the angular group $Y_i$ consists of two $A_i$ at $\pm G/2$, by grouping corresponding leaves. Its affine image and spectator braids are obtained as in stage 64, using the same level $s-i$ for both arms of that note.

The first special case is $Y_2$ itself. For $s<2w+2$ the table in stage 64 with $k=l=2$ and central index $s-2$ gives a hexagon for $s<2w$ and a box for $2w<s<2w+2$. Indeed the two external masses are equal and the breather phase relative to the mean changes sign at $s-2=2w$. Under that selection prescription the entrance is then never needed. For $s>2w+2$ one has
$$
                          0<G<p-2 .
$$

## One active constituent

Set $t=p-1$, $\sigma=t/2$, $\beta=(p+1)/2$, $b=(p+2)/2$, $v=(p-2)/2$, $h=(3p-2)/2$. At the crossed $Y_2,Y_2$ pole take $P=Y_2[0]$, $Q=Y_2[t]$. Perform the breather split on the **upper** 79 constituent on both sides. Here brackets give actual directions.
$$
\begin{aligned}
 E&=B_1[G/2-\beta], &H&=B_1[G/2+t+\beta],\\
 D&=A_1[G/2+1/2]+A_2[-G/2],&
 F_1&=A_1[G/2+t-1/2]+A_2[t-G/2].
\end{aligned}
$$
Then $P=D+E$, $Q=F_1+H$, $W=E+H=B_1[G/2+\sigma]$. The mixed lines also have independent routes
$$
 D=Y_1[1/2]+B_1[-G/2-\beta],\qquad
 F_1=Y_1[t-1/2]+B_1[t-G/2+\beta].
$$
Their positive formation gaps are $b\pm G/2$. These are simple poles since the $A_1$ on the participating sheet contributes the pole of $K_{1,1}(b)$ and the other sheet contributes a unit at $b\pm G$. They have rank 729 as the neutral partner acts by a scalar. The mixed $Y_1$ splittings use no new 729 besides these two daughters and the assumed $Y_1$. Both $Y_1$ and the $Y_2$ external label can be formed in independent encounters of the canonical $X_s$.

## Positive geometry

The two breathers lie outside the external directions and differ by $C$. The order of the central directions is $P,D,W,F_1,Q$. For $D$ use its two $A$ terms, both below $W$, and the subtraction of $E$ for its direction above $P$. For $F_1$ the only delicate inequality is $\arg W<\arg F_1$. It is precisely
$$
  2\cos(\delta G/2)\, M_2 \sin(\delta(t-G)/2)
             > 2\sin(\delta/2)\sin(\pi/3),\qquad \delta=\pi/T.
$$
It holds since $M_2>1$, $G<p-2$, and $1<t-G<p$. Thus the same two strict subdivisions exist as in entrance.md.

## Pole and coefficient

The charged line $D$ or $F_1$ has the active sheet of the ordinary 79 diagram and one spectator $A_2$. In the two exterior scalar residues the spectator multipliers are $K_{1,2}(\beta\mp G)$. The central mixed zero derivatives multiply by $K_{1,2}(\sigma\pm G)$. In the other two regular crossings the factors are $K_{1,2}(t+\beta\pm G)$. They are all units. Explicitly the $D_1$ arguments before adding $\pm G$ are
$$
  (p+2,T),\quad(p+1,T-1),\quad(2p+1,4p-1),
$$
respectively. For the alternative formation $K_{1,1}(b\pm G)$ they are $(p+2,T+1)$. Compare with the divisor of $D_1$ in entrance.md for $a=2w+1$. None of these shifted values meets it for integral $s\ge4$ at irrational $w$. The corresponding exact identity is
$$
 K_{1,2}(\sigma\pm G) K_{1,2}(\beta\mp G)
                      =K_{1,2}(t+\beta\pm G)
$$
by the same neutral self-fusion and inversion. Thus the two extra factors preserve the signed residue identity (1) of entrance.md, with the full regular $S_{F_1,D}$ in the middle. Its maximum order is zero by the known crossed exterior order and the scalar decomposition. Its normalized matrix is invertible there because $p$ misses the vector endpoints modulo the sheet periods. Treating the two 79 constituents as if a single elementary breather acted on both simultaneously would instead give a double absorption pole.

[one.py](../soliton_bootstrap_scripts/threshold/one.py) checks the mass decompositions, strict convex lifts and signed extra factor identities at six generic couplings, covering all allowed $s\ge4$ in each run. [Results](../soliton_bootstrap_scripts/threshold/one.py). These checks and this argument concern the specific entrance, not closure of all the mixed 729 amplitudes.
