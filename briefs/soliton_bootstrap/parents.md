# Second singlets of the 79, 378 and 3732

15 December 2026 · Codex (GPT-6)

[Vector calculation and notation](second.md) · [Charged fusion hypotheses](fusion.md)

## The coincident poles

Let $J:D\to P(-p/2)\otimes P(+p/2)$ be the measured outgoing image embedding. The following are **second** singlet contacts. The last column counts vector braid denominator hits before restriction.

| $D$ | $P$ | $p$ | $s_D$ | $t_2=T-2s_D$ | Hits |
|---|---|---|---|---|---:|
| $U=79$ | $V$ | $b=3w+1/2$ | $1/2$ | $T-1$ | 2 |
| $Y=378$ | $V$ | $w$ | 1 | $T-2$ | 2 |
| $Z=3732$ | $U$ | $c=w+1/2$ | $1/2$ | $T-1$ | 4 |

I keep the bare product of the normalised **vector** braids and the product of all constituent $F_{VV}$ factors separately. The bare daughter map already contains the fusion multipliers. Applying the multipliers once more would change the answer. [The order check](../soliton_bootstrap_scripts/second/orders.py) finds no pole or zero from the raw scalar factors, and net order zero from the top multipliers. For $Z$ the outside $UU$ crossings are regular and the two central crossings are exactly the tested $UU$ second contact. This is separate from the proposed order-five $ZZ$ pole elsewhere in the strip.

### Direct test for $U$

Write $t=t_2+h$. In one $UV$ crossing the apparent $h^{-1}$ term vanishes on $J\otimes I$. In the other it survives. [fuse.py](../soliton_bootstrap_scripts/second/fuse.py) differentiates the cleared vector numerator and denominator to get the first finite part of the former and the residue of the latter. It restricts their product on the remaining leg and checks leakage before using the projected matrix. The first cancellation is tested on the whole embedding.

| Error or ratio | $\sqrt7$ | $e$ |
|---|---:|---:|
| Full $UU$ second singular value divided by first | $6.36\,10^{-12}$ | $7.31\,10^{-14}$ |
| Fit to independently solved affine cup and cap | $2.02\,10^{-11}$ | $3.07\,10^{-13}$ |
| Leakage from outgoing pair at leading order | $2.34\,10^{-11}$ | $4.98\,10^{-13}$ |
| Maximum error in $h\check S(t_2+h)$ at $|h|=10^{-6}$ | $3.37\,10^{-5}$ | $2.23\,10^{-5}$ |

All 6,241 directions in 433 total weights enter the singular value calculation. The two-sided finite-displacement check has errors proportional to $|h|$ between $10^{-4}$ and $10^{-6}$. At the smallest displacement numerical cancellation in the first crossing makes the averaged estimate less reliable. The singular values refer to the analytically extracted coefficient. [Calculation](../soliton_bootstrap_scripts/second/fuse.py).

## A smaller calculation of the entire leading map

For $P$ of dimension $n$, let $R$ be the bare $PP$ map. At $t_2$ write its leading coefficient as $L=\operatorname{vec}(C)\operatorname{vec}(M)^{\mathsf T}$, including the coefficient in $M$. For $P=V$ this comes directly from the vector polynomial. For $P=U$ it comes from the preceding calculation, cross-checked by the reduction below. The bare four-crossing word is
$$
 K_{23}(h)\,[R_{12}(t_2+h)R_{34}(t_2+h)]\,H_{23}(h)(J\otimes J)
$$
with $H(h)=R(t_2+p+h)$ and $K(h)=R(t_2-p+h)$. Only the central two maps have poles. Index the first crossing by $H_{ab,jk}$ and use input indices $i,j,k,l$. At $h=0$ check **both** identities
$$
 \sum_{ija}M_{ia}H_{ab,jk}J_{ij,A}=0,\qquad
 \sum_{bkl}H_{ab,jk}M_{bl}J_{kl,B}=0.
$$
The two contractions are tested separately, leaving all free indices unsummed. Their vanishing kills the apparent double pole. It also kills the terms with one finite central braid and one pole, and the term with $K'(0)$. Only $H'(0)$ between two caps survives. Thus the simple coefficient is an outer product of
$$
 Q_{AB}=\sum_{ijklab}M_{ia}M_{bl}H'_{ab,jk}(0)J_{ij,A}J_{kl,B},\qquad
 Y_{ij,kl}=\sum_{ab}C_{ia}K_{jk,ab}(0)C_{bl}.
$$
The incoming functional is $\operatorname{vec}(Q)^{\mathsf T}$. The outgoing column comes from $Y=J C_D J^{\mathsf T}$. Check the latter equality after computing $C_D=J^\dagger Y\bar J$. This tests all output components. In particular the result does not come from a single large entry chosen as a proxy for rank. The largest intermediate square in this regrouping has side $n^2=6241$ and is stored sparsely.

[Implementation](../soliton_bootstrap_scripts/second/nested.py) · [calculation](../soliton_bootstrap_scripts/second/nested.py). For the 79 the factorisation agrees with the direct full residue to $4.77\,10^{-11}$ or better. For $Y$ and $Z$ the single-cap contractions, relative to the corresponding derivative contractions, have ratios below $4.6\,10^{-11}$. The outgoing factors are in the daughter image, both factors obey the affine equations and the two matrices are nonsingular in opposite-weight blocks. The smallest to largest singular value ratio of the $Z$ pairing is above $1.1\,10^{-5}$ in both runs. Their product is scalar to relative error below $3.4\,10^{-9}$. These are floating-point tests of the factorisation hypotheses. They do not provide an exact vanishing proof for all $q$.

### Spectral transport

[transport.py](../soliton_bootstrap_scripts/second/transport.py) determines the half-step intertwiner of $U$ from its first cup and the inverse second cup, fixing it on the top line. It commutes with the finite generators and anticommutes with $E_0,F_0$. I checked its square, verified that it sends the second line to the separately measured $UU$ first-pole image, and restricted its tensor square to the $3732$. This gives the same sign action on $Z$. The second shift is a full spectral period for these two parents, so no extra sign is inserted in their second-level comparison. [Calculation](../soliton_bootstrap_scripts/second/transport.py).

## Spectator and absolute normalization

For $U$ scatter the derived singular vector through each vector basis state using the two fused $UV$ maps. For $Y$ and $Z$ embed the derived cup into the four parent factors as $J C_D J^{\mathsf T}$. The vector spectator crosses each in turn at
$$
 t+d+p/2,\quad t+d-p/2,\quad t-d+p/2,\quad t-d-p/2,\qquad d=(T-2s_D)/2 .
$$
Compare every output, including off-diagonal spectator components, to the initial cup with the spectator on the left times $K_{DV}(t-s_D/2)K_{DV}(t+s_D/2)$. The $Y$ and $Z$ calculation uses one spectator input at a time. It also evaluates the four-braid word at $h=\pm10^{-4},\pm10^{-5}$ on a nonzero column selected from $Q$ and retains **all** output components. This last scaling control samples one column. The leading coefficient calculation above covers the complete domain.

[Direct spectator and scaling code](../soliton_bootstrap_scripts/second/large.py) · [calculation](../soliton_bootstrap_scripts/second/large.py). The three $U$ samples are the ones used for $V$. The higher-dimensional test uses $t=-0.322+0.177i$ at each coupling. See [the run table](second-checks.md) for the largest errors.

For normalization the actual $t$ coefficient is the trace of $C_D Q$ divided by $\dim D$, times the product of the constituent Gamma factors. This is the coefficient of the cup with the inverse cap. It is invariant under changing the basis of the daughter. [strength.py](../soliton_bootstrap_scripts/second/strength.py) compares it to the [first-neutral pole prediction](second.md) independently of the spectator calculation.

| Parent | $\lambda_D$ at $\sqrt7$ | $\lambda_D$ at $e$ | Larger relative error |
|---|---:|---:|---:|
| 27 | 736.232190 | 801.790121 | $7.1\,10^{-14}$ |
| 79 | 9300.10788 | 9983.27497 | $1.51\,10^{-11}$ |
| 378 | $2.14146426\,10^9$ | $1.95816791\,10^9$ | $7.39\,10^{-12}$ |
| 3732 | $7.22406420\,10^9$ | $7.13870864\,10^9$ | $6.74\,10^{-12}$ |

[Full values](../soliton_bootstrap_scripts/second/strength.py). Large coefficients here depend on the residue convention and the scalar. They are not probabilities. No conclusion about the physical norm is inferred.
