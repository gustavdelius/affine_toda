# Milestone 3

### Part VI · RSOS kinks

In [prp-rsos-kinks](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part6-soliton-smatrices/28-rsos.qmd#prp-rsos-kinks), let $4\le p<p'$ be coprime, $r=p'-p$ and $\gamma=\pi r/p$. Open `Toda.RSOS`.

1. [Signs](TodaExact/Signs.lean) proves the sign of each sine from its quotient and nonzero remainder. The integer step argument yields `signs_iff`. The theorem `dimensions_iff` characterizes strict positivity on the entire alcove by $p'\equiv\pm1\pmod p$. The equality `qdim_shift` covers $q\mapsto-q$. On the other branch `bad_block` constructs the four heights, proves the dimension product is negative and exhausts the two possible paths between the endpoints.
2. [Faces](TodaExact/Faces.lean) uses one square root per height. The theorems work for every consistent choice and `perHeight_sq` gives an explicit one. The two mixed sectors rotate the face in opposite directions and use $v\mapsto-3/2-v$. The argument $v=3i\theta/(2\pi)$ obeys the complex reversal law. The theorem `bad_entry` proves nonvanishing and the minus sign under conjugation.
3. [Kinks](TodaExact/Kinks.lean) indexes each matrix by admissible intermediate heights. In the sector labels `false` denotes the fundamental representation and `true` its conjugate. The definitions use the rotations and diagonal colour differences of [irf_a2.py](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/code/irf/irf_a2.py). The theorem `block_adjoint` treats complex rapidities. At any nonzero real rapidity, `adjoint_iff` characterizes the adjoint law in all four sectors by the two residues. It assumes the reversal law for the scalar factors and a nonzero scalar in the direct sector.
4. [Metric](TodaExact/Metric.lean) shows why even independent incoming and outgoing weights cannot repair the bad block. A nonzero entry forces their ratio to equal $-1$. The theorem `kink_obstruction` rules out a positive diagonal adjoint law on a specific two-dimensional block and, given the reverse inverse, rules out metric unitarity there. The weights can vary with rapidity. This scope covers rescalings preserving vacuum labels.

**Braiding assumption.** The theorem `unitary_iff` takes the two inverse identities for the normalized forward and reverse matrices as hypotheses. The lemmas `scattering_scale` and `normalize_braiding` show how a scalar cancels a bare braiding factor. The lemmas `compose_unitary` and `transfer_unitary` prove closure under composition and finite products. Derivation of the bare braiding equations, a construction of the scalar factor and identification with the perturbed conformal theory remain separate problems. The statements concern fundamental kinks.

### Part VII · Boundary Serre relation

[Serre](TodaExact/Serre.lean) formalizes [prp-serre-obstruction](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part7-half-line/35-quantum-symmetric-pairs.qmd#prp-serre-obstruction) in `Toda.Serre`. The ambient algebra can be noncommutative. The field acts centrally and $q\ne0$, $q-q^{-1}\ne0$. The structures `Node` and `Edge` give the precise Drinfeld–Jimbo hypotheses, including two-sided Cartan inverses. The proofs `cubic_e`, `cubic_phi` and `cubic_k` evaluate the three parts separately. With $s=\hat\epsilon_i$ and $t=\hat\epsilon_j$, `serre_obstruction` gives

$$
F_{ij}(b_i,b_j)=q c_i b_j+t\big((1-q)(1-q^{-1})s^2-q c_i\big) k_i^2 k_j .
$$

The proof includes nonadjacent commutation, zero parameters, the exact vanishing criterion in a nontrivial algebra, and membership of the Cartan monomial in the generated subalgebra when the coefficient survives. For $c_i=q^{-1}$ the result propagates on a connected diagram with a neighbour at each vertex. The theorem `character_values` gives the necessary conditions on scalar characters. It makes no existence claim for characters of an arbitrary quotient.

### Part VIII · Sine-Gordon defect

[prp-sgd-odd-jump](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part8-defects/38-defect-sine-gordon.qmd#prp-sgd-odd-jump) uses $m>0$ and real defect rapidity $\theta_d$. Open `Toda.Jump`.

- [JumpLinear](TodaExact/JumpLinear.lean) differentiates both nonlinear forces at the odd and even vacua, differentiates the exponential waves and cancels the common time factor.
- [Jump](TodaExact/Jump.lean) allows complex exponents, imposes the mass shell, $\operatorname{Re}\kappa>0$ and a nonzero amplitude pair. The equivalences `odd_modes` and `odd_spectrum` give $\kappa=m\cosh\theta_d$ and $\gamma=\pm m\sinh\theta_d$. For $\theta_d\ne0$ the plus branch has $A=0$ and the minus branch has $B=0$. The static kernel at zero has dimension two. The even vacuum has no localized mode of this form.
- [JumpKink](TodaExact/JumpKink.lean) checks the exact emission and absorption profiles against the nonlinear jump conditions for nonzero coupling. For $\theta_d>0$ it proves the rescaled limits at fixed position as time tends to $-\infty$ and $+\infty$, respectively. The theorem `tail_modes` checks that the leading coefficients give the corresponding nonzero modes.
