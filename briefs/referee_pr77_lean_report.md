# Referee report: Lean proof notes in PR #77

- **Date:** 15 December 2026.
- **Reviewer and model:** Claude Opus 5.5 (Claude Code), one agent, no subagents. **This pass is not model-diverse.** It was run by Claude, which drafted the book text. The earlier Part IX statement check (`briefs/toda_ix_lean_statement_check.md`) was also a Claude pass.
- **Revision:** worktree at `413a4f9` (the brief commit). It differs from the reviewed SHA `372b31f47a69dba9dc0bf58bd1efc84853d0c890` only in `briefs/README.md` and `briefs/referee_pr77_lean.md` (`git diff --stat 372b31f HEAD`). The base is `fc73246`.
- **Checks actually run:**
  - `python3 check-refs.py`: all PASS.
  - `python3 code/check_affine_lean.py --links-only`: "PASS 115 theorem citations in Parts I–VIII, 2450 audited declarations".
  - `code/check_orientation.py`: 10 PASS. `code/check_well.py`: 4 PASS.
  - My own scripts in `briefs/referee_pr77_lean_scripts/`, calculations C1–C6 below: all PASS.
  - A source search of `lean/` for `sorry`, `admit`, `axiom`, `extern`, `implemented_by`, `native_decide` and `opaque` found none.
  - A sweep of every backticked Lean name in chapters 45–48, Appendices C and E and the Outlook: every name resolves to a declaration in `lean/`.
- **Limitations:**
  - No Lean build. No `.lake` exists in this worktree or in the editor's checkout, and I did not download Mathlib. All comparisons are at source level: I read the declarations, structures and definitions. Elaboration is untested, so I rely on the recorded audits for the facts that the files compile and use only the allowed axioms.
  - The literature for the reflection-sign question (hep-th/9306002 with its erratum, hep-th/9712197) is not available locally (`papers/` and `~/referee-copy/papers/` do not exist). Those citation verdicts are **unclear**.
  - I did not re-prove the printed (paper) proofs of the new Part IX theorems. I checked only that the Lean statements imply the printed statements.
  - The 13 Partial rows in Parts VI–VIII marked "signatures" in the table were checked by reading the cited theorem statements against the note. I did not re-derive their mathematics independently.

## Summary

All 63 coverage assertions are **correct** in the sense of the brief: no note claims more than its Lean theorem gives. I found no wrong theorem. The findings are two citation gaps, one statement that needs a precision fix, one nearly vacuous note, and one process point about labels.

### Wording that could mislead, ranked by consequence

1. **Chapter 33, `prp-sg-k-unique` (i): missing "generic y" in a [Theorem] statement.** This is a precision fix to the theorem statement, not to its Lean note. Statement (i) says that with general $c_j$ and $\hat\epsilon=0$ "a non-zero solution exists if and only if $c_0c_1=q^{-2}$". At $y^4=1$ this fails: for generic $c_0,c_1$ the eight equations have a one-dimensional solution space (C4). The Lean note (33:162) already says "Part (i) also needs a generic spectral parameter", but the statement does not.
   - **Replacement** for the opening of (i) at line ~158: "(i) With general coefficients $c_j$ in place of $q^{-1}$ and $\hat\epsilon=0$, a solution that is non-zero for generic $y$ exists if and only if $c_0c_1=q^{-2}$."
2. **Chapter 19, line 273 (`prp-an-zeros`), "Complete for regular cyclic one-solitons".** The converse in part 2 (a net zero is an isolated eigenvalue) does not follow from `Toda.Net.isolated_net_count`, which assumes the point is already isolated. It needs `Toda.Sheet.isolated` (`lean/affine_toda/TodaSheet/Spectrum.lean:31`: isolated ↔ on the sheet and an eigenvalue) together with `Toda.Net.classification` (eigenvalue ↔ net order ≠ 0). The result is true, and the coverage claim stands, but the citation is incomplete.
   - **Replacement:** add after the sentence that cites `isolated_net_count`: "`Toda.Sheet.isolated` in `lean/affine_toda/TodaSheet/Spectrum.lean` and `Toda.Net.classification` give the converse."
3. **Chapter 48, line 158 (`lem-overlap`), "Complete".** The statement asserts $\Delta_{kl}\ge0$. Neither of the two cited theorems gives this. `Toda.Newton.overlap_nonneg` (`lean/toda_lattice/Overlap.lean:80`) does. The earlier comparison (`toda_ix_lean_statement_check.md`, row lem-overlap) has the same omission.
   - **Replacement:** "Complete: `Toda.Newton.overlap_eq`, `Toda.Newton.overlap_nonneg` and `Toda.Newton.overlap_identity` in `lean/toda_lattice/Overlap.lean`, …".
4. **Chapter 14, line 47, "Partial".** `floating_endpoints` and `floating_cn` evaluate (-@eq-floating-h) at $B=0,2$ and substitute $h=2n$, $h_\vee=2n+2$. This is two lines of arithmetic. Calling it a partial formal proof suggests more than it gives. Low consequence.
   - **Replacement:** "**Formal proof.** Only the arithmetic: `Toda.Classical.floating_endpoints` and `Toda.Classical.floating_cn` in `lean/affine_toda/TodaClassical/Folding.lean` evaluate (-@eq-floating-h) at its endpoints and for $c_n^{(1)}$. The interpolation law itself is an input."
5. **New [Theorem] labels in chapter 48 (process, not wording).** `thm-subsequence-vacuum` and `thm-full-vacuum` are new [Theorem] statements. Their Lean coverage is complete (rows 48:731 and 48:910). AGENTS.md lets a new [Theorem] label stand only after an independent referee pass of the printed proof, and asks for every such label to be listed in the PR description. This pass is not model-diverse and did not check the printed proofs. I do not recommend changing the labels from the Lean check alone, in either direction. Appendix E line 63 already says "The printed proofs have not yet been checked independently" for the continuum limit. Lines 62 and 942 say no such thing for the two Hamiltonian theorems. The editor may want the same caveat there, or the PR description should list both theorems.
6. **Novelty, 48:942 and Appendix E line 62: "new … for non-Hermitian potentials".** This is a priority claim, not a claim that formalization supports. The context the text gives is accurate:
   - Trotter's approximation of semigroups;
   - the indefinite-metric semigroup of Jakóbczyk and Strocchi;
   - the conformal constructions of Guillarmou–Kupiainen–Rhodes and of Yao;
   - Fröhlich for sine-Gordon.

   I did no literature search beyond `references.bib`, so the verdict is **unclear**. It is not contradicted by anything cited.

## The 63-row comparison

Verdict = whether the "Formal proof" note's coverage assertion is correct. "Sig." means the cited Lean statements were read and matched to the note, without an independent re-derivation of the mathematics.

### Parts I–VIII (41 notes)

| Row | Status printed | Lean (main) | Verdict | Supported scope | Evidence / gap |
|---|---|---|---|---|---|
| 02:187 | Complete for LY unitarity, crossing, bootstrap | `LeeYang.S_unitarity/S_crossing/S_bootstrap`, `bulk_poles` | correct | named formulas, meromorphic | C5: $f_{2/3}$ identities at 10 complex points, ≤1e-14 |
| 04:44 `prp-krein-spectrum` | Complete | `Krein.multiplicity`, `evolution_preserves` | correct | whole statement | `System`: $J$ Hermitian, $J^2=1$, $H^\dagger=JHJ$. Algebraic multiplicity is the root multiplicity of the charpoly. Neutrality and preservation of the form are included |
| 06:49 | Complete for untwisted marks | `kac_labels`, `normalized_marks` | correct | untwisted marks | Mathlib `affineMarks`: $n_0=1$, positive, $\sum n_j\alpha_j=0$ |
| 06:99 | Partial | `cn_restriction`, `cn_mass` | correct | $a_{2n-1}\to c_n$ restriction | Sig.: the orbit-size weighting is explicit |
| 07:172 | Complete for six-vertex | `Six.r_unitarity`, `ybe_braid`, `jimbo` | correct | named matrix, regular $z$ | C5: braid relation and unitarity of (-@eq-six-vertex) PASS |
| 09:49 | Complete for the minimum | `unique_vacuum` | correct | minimum | C7: convexity derivation. Hypotheses: $m,\beta,n_j>0$, $\sum n_j\alpha_j=0$, roots separate points |
| 09:124 | Complete for sum rule and cyclic masses | `mass_sum_rule`, `physical_basis`, `mass_eigenvector` | correct | named formulas | C5: $a_n$ eigenvalues $4m^2\sin^2(\pi a/h)$ and trace, $n=2,3,5,7$ |
| 10:61 | Complete for the bilinear equation | `moving_soliton` | correct | bilinear identity only | C5: sympy one-soliton. The note correctly says the field needs nonzero $\tau$ |
| 10:124 | Complete for $a_n$ bilinear | `Waves.solution` | correct | bilinear identity, regular interactions | C5: two- and three-soliton $a_3$, $a_4$, ≤1e-12. A bilinear identity alone does not give a nonsingular field; the note does not claim one |
| 11:51 `prp-hirota-energy` | Complete | `Waves.regular_slice` | correct | whole statement | Hypotheses: Re cosh θ>0, interactions ≠0, τ≠0 on the slice. Gives $E=\sum M\cosh\theta$, $M=(2/\beta^2)h\,m_a$ |
| 11:63 `prp-theta-reality` | Complete | `Theta.reality`, `parity_components`, `energy_momentum_real` | correct | whole statement | Energy reality uses $M_{\bar a}=M_a$, which the mass symmetry supplies |
| 12:29 | Complete for (-@eq-n-point-couplings) | `n_point_couplings` | correct | named formula | Lean potential $(m^2/\beta^2)\sum n_j(e^{\beta\alpha_j\cdot\phi}-1)$. Its mixed derivative equals the printed formula |
| 13:49 | Complete for unitarity, crossing, duality | `Particle.unitarity/crossing/duality` | correct | named formula, all ranks | C5: $n=2..5$, all $a,b$, ≤4e-14 |
| 14:47 | Partial | `floating_endpoints`, `floating_cn` | correct | arithmetic only | Item 4 above: nearly vacuous |
| 16:161 | Partial | `super_sinh_gordon_components`, `bosonic_mass` | correct | bosonic sector | $V''(0)=4m^2$, mass $2m$ (own derivation). Fermions excluded, as the note says |
| 18:126 | Partial | `phase_orbit`, `static_a3` | correct | orbit count $h/\gcd(a,h)$ | Topological charges and the static classification are left open, as stated |
| 19:65 `thm-jordan-chains` | Partial | `WeakDomain.jordan_chains` | correct | conditional result | R1–R3 are encoded as Taylor tails in `Channels`. "Root space = algebraic multiplicity at isolated points" is not formal |
| 19:103 `lem-wronskian` | Partial | `Wronskian.transmission` | correct | $k\ne0$ | |
| 19:162 `prp-net-count` | Partial | `ProdDet.chapter_product`, `Mult.chapter_count`, `Fred.net_theorem` | correct | conditional result | `R A z = A.resolvent(−z)`, so $R(-P)z=(P-z)^{-1}=R_0$. The trace-ideal `Ideals` hypothesis at one point is assumed. `Channels` = X1–X3. `mult` = algebraic multiplicity |
| 19:164 scope paragraph | — | `Generation.continuum`, `error_function`, `Heat.HasTrace` | correct | explicit cyclic specialization | Unconditional for regular $a_n$ one-solitons. `HasTrace` = trace class plus convergent partial traces |
| 19:231 `thm-hirota-factorization` | Partial | `Jost.factor`, `Green.compact_frame` | correct | conditional | |
| 19:273 `prp-an-zeros` | Complete for regular cyclic | `Cyclic.bound_iff`, `isolated_net_count`, … | correct, **citation incomplete** | whole statement | Item 2 above. The $a_4$ example is covered by `Sheet.a4_spectrum`, `Sheet.a4` |
| 19:306 `prp-cn-threshold-blocks` | Partial | `Folded.spectral_order`, `Pair.threshold_block` | correct | conditional | C9: recomputed $\partial\lambda=-(2\kappa)^{-1}\partial\kappa$, $A'=1/(2m_a)$, and the channel $(n-a)$ tail |
| 19:354 `prp-hirota-form` | Partial | `Cyclic.scattering_solution`, `Pair.solution` | correct | away from transmission pole | |
| 22:116 | Partial | `physical_crossing/unitarity`, `two_crossing/two_unitary` | correct | rank one, scalar law assumed | Sig. |
| 28:69 `prp-rsos-kinks` | Partial | `RSOS.dimensions_iff`, `RSOS.unitary_iff` | correct | (1) positivity; kink criterion given the scalar law | C6: $d_h>0$ ⇔ $p'\equiv\pm1$ (mod $p$), $p=4..13$, 0 mismatches. `unitary_iff` assumes the conjugation law, $f\ne0$ and the braid inverses, as the note says |
| 29:255 `prp-ly-reflection` | Complete | `LeeYang.reflection`, `negative_not_reflection` | correct | whole statement | C1: three equations for $b=0,-2,0.37,0.3+0.8i,\sqrt2$, ≲1e-27. $-K_{(1)}$ fails the bootstrap (residual ≥0.48) |
| 33:82 | Partial | `Symmetry.coproduct`, `left_coideal` | correct | coideal inclusion | Sig. The Hopf-subalgebra exclusion is not formal, as stated |
| 33:113 | Partial | `Symmetry.reflection` | correct | conditional (inverse assumed) | Sig. |
| 33:162 `prp-sg-k-unique` | Partial | `sg_k_unique`, `unshifted_pointwise` | correct | (ii) for $y^4\ne1$; pointwise criterion | C4: (i) and (ii) PASS at generic $y$. At $y^4=1$ the nullity is 1 for generic $c_j$, so the statement needs "generic $y$" (item 1) |
| 34:68 | Partial | `fusion_intertwines`, `boundary_fusion` | correct | up to scalar | Sig.: `Regular r y` hypotheses |
| 35:123 `prp-serre-obstruction` | Complete | `Serre.serre_obstruction`, `nonadjacent` | correct | whole statement | C2: (-@eq-serre-obstruction) in $V$, $V^{\otimes2}$, $V^{\otimes3}$ of $U_q(sl_3)$, random $c,\hat\epsilon$, ≤3e-15. Lean `Node`/`Edge` are the Drinfeld–Jimbo relations, so the result is the universal identity, not one representation |
| 35:169 `prp-one-dim-modules` | Partial | `Serre.character_values` | correct | part (i) | Own derivation: χ of the cubic gives $y\,((1-q)(1-q^{-1})x^2-1)=0$ |
| 36:37 | Partial | `Breather.lowest` | correct | $n=1$, $\eta=\pi/2$, $\vartheta=0$ | Sig. |
| 37:299 | Complete for amplitude identities | `T_unitarity/crossing/bootstrap`, `fusion`, `transmission_phase`, `Tbar_pole`, `excited` | correct | named identities | Sig. `transmission_phase` needs Re $b\equiv3$ (mod 6), matching the text |
| 38:316 `prp-sgd-odd-jump` | Complete | `odd_/even_linearization`, `odd_modes`, `even_excluded`, `*_tail`, `tail_modes` | correct | whole statement | C3: own linearization. $\det=2\kappa(\kappa-m\cosh\theta_d)$; $A=0$ / $B=0$ for $\gamma=\pm m\sinh\theta_d$. At $\theta_d=0$ the kernel is two-dimensional and static (Lean `static_kernel`). For the even vacuum $m\to-m$ gives Re κ<0. The tails are matched for $\theta_d>0$, the range the statement uses |
| 39:69 | Partial | `Defect.types` | correct | Lagrangian identity | Sig. |
| 39:329 | Partial | `gauge_minus_iff`, `gauge_plus_iff`, `poly_all` | correct | local identities | Sig. |
| 40:51 | Partial | `cyclic_delay` | correct | regular configurations | Sig. |
| 41:106 `thm-t-triangle` | Complete | `Symmetry.triangle` | correct | whole statement at fixed generic θ | Own reading: `finrank = 1` on the intertwiner space; $X\otimes Y\otimes D\to D\otimes Y\otimes X$ matches the book; `D.V` arbitrary (infinite-dimensional allowed). Ř is assumed to intertwine (from ch. 7). Extending from generic θ to all θ is continuity, which is not formal |
| 42:152 | Partial | `crossing_I/II_product`, `fusion_physical`, `physical_wrong_sign`, `scalar_recurrence` | correct | $a_2$ only | `physical_wrong_sign` excludes every diagonal conjugation at $r=+e^{-i\pi\omega}$ for $a_2$. It does not cover the sign choice for $a_3$, $a_4$; the note says higher ranks are unchecked |
| 43:151 | Partial | `dress_reflection/unitary`, `sinh_fusion`, `defect_fusion_k` | correct | conditional (scalar identity assumed) | Sig. |

### Part IX (22 notes)

| Row | Status printed | Lean (main) | Verdict | Supported scope | Evidence / gap |
|---|---|---|---|---|---|
| 46:47 `thm-bounded-weight` | Complete | `Cylinder.existence` | correct | whole statement | Any real charges |
| 46:69 `thm-coulomb-gas` | Complete | `coulomb_gas_formula`, `boltzmann_bounds` | correct | whole statement | |
| 46:124 `thm-krein-transfer` | Partial | `transfer_vacuum` | correct | $L^2(\nu)$ representation | The Krein structure contains compactness, the trace bound, the adjoint, Θ-commutation, the conjugate spectrum and the multiplicities |
| 46:186 `thm-vacuum-energy` | Partial | `transfer_vacuum` | correct | $L^2(\nu)$ | `lattice_vacuum` is conditional, as 46:233 says |
| 47:100 `prp-continuum-limit` | Complete | `Cluster.finite_volume_existence` | correct | whole statement | `uv` = sInf over multisets with card ≥2 and positive deficit = book's minimum. `admissible` = (-@eq-external-charge-condition) |
| 47:201 `prp-necessity` | None | — | correct | no proof located | The only divergence theorem is `Shell.uv_divergence` |
| 47:229 `thm-below-2pi` | Complete | `NN.Grid.finite_volume` | correct | whole statement | The uniform bound holds for meshes whose cells contain the insertions, as the note says |
| 47:243 `lem-newton` | Complete | `newton_bound` | correct | stronger (coincident sites) | |
| 47:265 `lem-multiple-sites` | Complete, stronger | `Mode.log_bound`, `wick_majorant` | correct | stronger | |
| 47:298 `lem-nn-integral` | Complete | `NN.integral_bound` | correct | whole | |
| 47:344 `prp-uv-divergence` | Complete | `Shell.uv_divergence` | correct | any meshes $a\to0$ | |
| 48:24 | None | — | correct | none located | |
| 48:56 `thm-nn-distances` | Complete | `nth_neighbour_integral` | correct | whole | $C$ also depends on the cap $D$ (48:76 says so) |
| 48:158 `lem-overlap` | Complete | `overlap_eq`, `overlap_identity` | correct, **citation incomplete** | whole | The "≥0" clause is `overlap_nonneg` (item 3) |
| 48:183 `lem-unit-majorant` | Complete | `Mode.unit_majorant` | correct | radii up to $D$ | |
| 48:231 `lem-tightness` | Complete | `Geometry.tightness` | correct | stronger | |
| 48:309 `lem-nested-scales` | Complete, sharper | `Forest.nested_bound` | correct | stronger | Checked lightly |
| 48:334 `thm-cluster-bound` | Partial | `cluster_bound`, `parameters` | correct | meshes containing insertions | |
| 48:419 `thm-window` | Complete | `finite_volume_existence` | correct | whole | The scope paragraph at 48:428 is accurate |
| 48:441 `lem-stability` | None | — | correct | none located | |
| 48:731 `thm-subsequence-vacuum` | Complete | `Schedule.hamiltonian_subsequence` | correct | whole statement (β=0 also allowed) | C10 |
| 48:910 `thm-full-vacuum` | Complete | `full_hamiltonian`, `same_evolution` | correct | whole statement | C10. That $E_0$ agrees across schedules is one line: it is the minimal real part of the spectrum of the same $H$ |

### Totals

| Part | Notes | correct | wrong | unclear | of which citation incomplete |
|---|---|---|---|---|---|
| I (02, 04) | 2 | 2 | 0 | 0 | 0 |
| II (06, 07) | 3 | 3 | 0 | 0 | 0 |
| III (09, 10, 11) | 6 | 6 | 0 | 0 | 0 |
| IV (12, 13, 14, 16) | 4 | 4 | 0 | 0 | 0 |
| V (18, 19) | 8 | 8 | 0 | 0 | 1 (19:273) |
| VI (22, 28) | 2 | 2 | 0 | 0 | 0 |
| VII (29, 33–36) | 8 | 8 | 0 | 0 | 0 |
| VIII (37–43) | 8 | 8 | 0 | 0 | 0 |
| IX (46–48) | 22 | 22 | 0 | 0 | 1 (48:158) |
| **Total** | **63** | **63** | **0** | **0** | **2** |

- The count matches the brief: 41 + 22. Lines 46:12 and 47:37 are headings, not notes. Introduction line 29 is prose. The 19:164 scope paragraph is reviewed in the table but is not counted among the 41.
- Printed statuses: Complete 23, Complete for 11, Partial 26, None 3.
  - Parts I–VIII: Complete 7, Complete for 11, Partial 23.
  - Part IX: Complete 16, Partial 3, None 3.

## Additional prose and summaries

All correct unless noted.

- **Chapter 19 line 164**: correct (row above).
- **Chapter 45 lines 78–80 (H3–H5)**: correct.
  - H3 "complete Lean proofs" covers `thm-below-2pi` and `thm-window`. Both are Complete.
  - H4 and H5 state the β²<2π, rational-length, site-by-site Wick scope of `thm-full-vacuum` and list the open parts accurately.
- **Chapter 46**: correct.
  - Line 12 defines "Complete" as implication under no stronger hypotheses. I used the same rule.
  - Lines 90, 147, 161, 177, 225 and 233 name files and theorems that exist.
  - Line 233 states correctly that `lattice_vacuum` is conditional.
- **Chapter 47**: correct.
  - Line 27: own check C8. The denominator is ≤ Σ|α|² ≤ 2|S|, so the ratio is ≥ 4π(1−1/|S|) ≥ 2π. A pair with α·β ≤ −1 gives at most 4π. Ratio ≤ c < 4π forces |S| ≤ 4π/(4π−c).
  - Line 37: the evenness step is right. $(s+L)^2-s^2=2\langle s,L\rangle+L^2$, with $2s\cdot\ell=\ell^2\langle s,\ell^\vee\rangle\in2\mathbb Z$ for long ℓ and $L^2$ even.
  - Lines 131, 157, 174, 186, 188, 253, 322, 333 and 354 name existing files and declarations. Line 333 states the root-vector and cell-centre hypotheses accurately.
- **Chapter 48**: correct.
  - Line 752: own check. `Schedule.rational` sets $N=t+1=q(i+2)$ and $N_x=w+2=p(i+2)$, the book's meshes, with $L=N_x/N=p/q$.
  - Lines 525 and 529 state the scope of `finite_volume` and `radius_bounds` accurately.
  - Lines 604, 803 and 818 correctly flag the hypotheses that stay assumed (`wick_vacuum`; `PositiveOrders` and `GasLimits`, discharged through `positive_of_gas`).
  - Lines 76, 167, 195, 219, 238, 283, 295, 320, 347, 428, 477, 493, 495, 503, 550, 577, 656, 675, 700, 719, 788, 820, 871, 900 and 924 are pointers to files whose theorems exist. I did not unpack each one.
  - Line 942: novelty is unclear (item 6).
- **Introduction line 29 and Appendix C lines 17–27**: accurate. The CyclicVolume specialization keeps the mesh and insertion hypotheses of `thm-below-2pi`. `chargeRoot` gives squared norm 2 and marks 1.
- **Appendix E**: correct. Lines 15, 36, 46, 48, 52, 54 and 59–63 each match the scope found above.
  - Line 46 "At $\theta_d=0$ the two localized modes are static" agrees with C3.
  - Line 54 "for $r=2$" agrees with row 42:152.
  - Lines 62 and 63: see items 5 and 6.
  - The label words are unchanged by the PR. Only text after the label was edited.
- **Outlook and chapter 50**: correct.
  - The new sentences state the β²<2π, rational-length scope and list the open problems: the window, a simple vacuum, correlations, and traces.
  - Chapter 50's table rows omit "site-by-site Wick ordering" and "$\lVert\alpha_j\rVert^2\le2$". They refer to `thm-full-vacuum`, which states both. This is acceptable for a summary table.
- **Literature**: unclear. The sign of GZ eq. (3.51) and DPTW eq. (2.8) (hep-th/9306002 with erratum, hep-th/9712197) could not be checked: no local copies. This text predates the PR. In Parts I–VIII the PR changed only formal-note lines, apart from chapter 19.

## Calculations

All scripts are in `briefs/referee_pr77_lean_scripts/` and were written from the book's definitions.

- **C1** `ly_check.py`: Lee–Yang boundary $K_b$, unitarity, crossing and the bootstrap. 9 PASS.
- **C2** `serre_check.py`: (-@eq-serre-obstruction) in three representations of $U_q(sl_3)$, whose relations are checked first. 3 PASS.
- **C3** Written derivation for ch. 38. With $u=A+B$, $w=A-B$, $\sigma=e^{-\theta_d}$, the odd linearization of (-@eq-sg-defect-conditions) is $(\kappa-m\sigma)u+\gamma w=0$ and $-\gamma u+(\kappa-m\sigma^{-1})w=0$.
  - Its determinant, with $\gamma^2=\kappa^2-m^2$, is $2\kappa(\kappa-m\cosh\theta_d)$.
  - Hence $\kappa=m\cosh\theta_d$, and $A=0$ for $\gamma=m\sinh\theta_d$, $B=0$ for $\gamma=-m\sinh\theta_d$.
  - At the even vacuum the signs give $\kappa=-m\cosh\theta_d$, which is excluded.
  - This matches the Lean `rows` exactly.
- **C4** `sg_k_check.py`: the intertwining system of (-@eq-sg-coideal-rep) with general $c_j$. 3 PASS, plus the nullity table at $y^4=1$.
- **C5** `parts1_4_check.py`, 6 PASS:
  - six-vertex braid relation and unitarity;
  - Lee–Yang bulk;
  - $a_n$ S-matrix unitarity, crossing and duality;
  - $a_n$ masses;
  - Hirota bilinear equation for one to three solitons.
- **C6** `rsos_check.py`: the quantum-dimension positivity criterion. PASS.
- **C7** Convexity: $\sum n_j(e^{\beta\alpha_j\cdot x}-1)\ge\beta\sum n_j\alpha_j\cdot x=0$, with equality only if every $\alpha_j\cdot x=0$.
- **C8** The threshold arithmetic for chapter 47 above.
- **C9** The chapter 19 threshold-block recomputation (previous session, recorded in the checkpoint).
- **C10** Part IX Hamiltonian unpacking.
  - `Schedule` gives square meshes with $a=1/(t+1)$.
  - `scaledRadius`$=\rho(V_a)$, so the energy is $-N\log\rho$.
  - `energyGraph` is the right derivative with the generator sign of the book.
  - `dualPair` is the graph of the Krein adjoint for $[x,y]=\langle x,Sy\rangle$.
  - Nothing in these theorems extends to correlations, uniqueness of the vacuum or infinite volume. The book says so at 48:754 and 48:926.

## Unchecked clauses

- **No build.** Elaboration is not tested. That the files compile and that the axioms are the allowed three rests on the recorded audits.
- **Partial rows marked "Sig."** in Parts VI–VIII: the mathematics was not independently re-derived.
- **`thm-t-triangle`:** extending from fixed generic θ to all θ.
- **Literature citations:** see above.
- **Printed proofs** of the new Part IX theorems were not re-checked.
- **Novelty claims:** see item 6.

## Disagreements with earlier comparisons

- **lem-overlap:** `toda_ix_lean_statement_check.md` marks it Complete with `overlap_eq` and `overlap_identity`. The ≥0 clause needs `overlap_nonneg` as well. The verdict is the same; the citation is incomplete.
- **Elsewhere:** no disagreement with that file's Part IX verdicts.

## Changes needed before merging

1. Chapter 33, `prp-sg-k-unique` (i): add "for generic $y$" (item 1).
2. Chapter 19 line 273: cite `Toda.Sheet.isolated` and `Toda.Net.classification` for the converse (item 2).
3. Chapter 48 line 158: cite `Toda.Newton.overlap_nonneg` (item 3).
4. Optional: reword chapter 14 line 47 (item 4).
5. PR description: list `thm-subsequence-vacuum` and `thm-full-vacuum` as new [Theorem] labels without an independent check of the printed proof (AGENTS.md). Consider adding the "printed proofs not yet checked independently" caveat to Appendix E line 62.

## Integration

Applied on 15 December 2026 by Claude, which also wrote this report, so the fixes were checked against my own calculations, not a second referee's.

- Item 1 applied: the chapter 33 `prp-sg-k-unique` (i) now says "a solution that is non-zero for generic $y$". Verified by C4.
- Item 2 applied: the chapter 19 line 273 note now cites `Toda.Sheet.isolated` (`TodaSheet/Spectrum.lean`) and `Toda.Net.classification` (`TodaNet/Count.lean`) for the converse. Both statements were reread before the edit.
- Item 3 applied: the chapter 48 `lem-overlap` note now cites `Toda.Newton.overlap_nonneg`.
- Item 4 (chapter 14 wording) and item 5 (PR description, Appendix E caveat) are left to the editor.
- `check-refs.py` all PASS. `check_affine_lean.py --links-only` PASS, with 117 citations (two added).
