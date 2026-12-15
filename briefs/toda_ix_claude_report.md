# Claude review of the Part IX Lean proofs and book text

- **Date:** 15 December 2026.
- **Models:** coordinator Claude Fable 5.2 (build and audit, first session) and Claude Opus 5.5 (second session); eleven reviewers, all Claude Opus 5.5 subagents. **This pass is not model-diverse.** All reviewers are Claude models; the work under review was written by Codex.
- **Reviewed commit:** `3c8b285` (Prove the full-sequence Toda Hamiltonian and mesh independence below two pi). **Actual snapshot:** `25c8eb8`, which differs from `3c8b285` only in `briefs/`.
- **Viking jobs:** 39535618 (clean build of all 316 modules and all 29 audits, coordinator); 39535999 (non-vacuity and axiom probe, item 1). Job 39535989 failed only in a reviewer's own helper lemma.
- **Brief:** `briefs/toda_ix_claude_handover.md`. Shared reviewer instructions, scripts, outputs and each reviewer's findings: `briefs/toda_ix_claude_scripts/<tag>/` (copied from `referee_scratch/toda_ix_claude/`). Progress log: `briefs/toda_ix_claude_checkpoint.md`.

Every reviewer worked from the book's definitions and the Lean source, wrote its own scripts and did not reuse the book's check scripts. The coordinator then checked each reported flaw against the text (AGENTS.md Rule 1) and rejected one finding (§9). Line numbers refer to `part9-foundations/48-continuum-window.qmd` unless a file is named.

## 1. Summary

**No error was found in the mathematics, in the Lean statements or in the build.** The two theorems `thm-subsequence-vacuum` (l. 704) and `thm-full-vacuum` (l. 882) are proved in the text. Their Lean forms `hamiltonian_subsequence` and `full_hamiltonian`/`same_evolution` match the printed statements or are more general, carry no surviving hypothesis, and depend only on `propext`, `Classical.choice` and `Quot.sound`. The reviewers' own scripts ran about 490 checks with no unexplained failure (§8).

The flaws are in the book's exposition. In decreasing order of weight:

1. **The spatial length must be rational, and the book never says so** (§4.1). For irrational L no admissible mesh sequence exists, so both theorems are vacuously true there.
2. **The scope of the new results is stated loosely in other chapters** (§4.2). The H5 row of ch. 45 omits β² < 2π. The gap-map figure script of ch. 45 now crashes, and its stored figure is stale. The Outlook and the ch. 48 Notes say nothing about the Hamiltonian results.
3. **Attribution** (§4.3). Ch. 47 l. 356 credits Benfatto–Gallavotti–Nicolò with the sub-threshold range, which they do not treat. The ch. 48 Notes omit the nearest prior art. Appendix E claims originality for the sine-Gordon case too, where this range is classical.
4. **Minor wording points** (§4.4): an ambiguous quantifier order at l. 778, the undefined term "refining sequence", and several overloaded symbols.

**Label recommendation:** keep **[Theorem]** on both `thm-subsequence-vacuum` and `thm-full-vacuum`, once rationality of L is stated. Each has a complete proof in the text that this pass checked step by step, and a clean Lean proof. One caveat: both rest on the Euclidean finite-volume limit `thm-below-2pi` (ch. 47) for the convergence of the split-gas partition function Ξ^±. That theorem is formalized (`Toda.NN.below_two_pi`, `Grid.square_limit`, `OS.signed_limit`, all audited), but its printed proof is still marked "awaiting independent check" (45:78) and was **not** refereed in this pass (§7).

## 2. Build and audit (handover "Reproduce on Viking")

**Verdict: correct.**

- **Job 39535618.** Submitted from this worktree's `lean/toda_lattice` at `25c8eb8` (snapshot SHA-256 `4ad681d5…0092`, 350 files). The log says "Module removed or moved, starting a clean project build". 316 modules were built from source and none was replayed. The build took 5 min 50 s, the job 8 min, exit code 0, Lean 4.36.0. Log: `/home/gustav/Git/affine_toda/referee_scratch/viking/logs/39535618.log`.
- **`compare_log.py`.** All 29 audit outputs are byte-identical to the committed `audit*.txt` records, with names in file order: 1,272 distinct theorems, 84 of them in `AuditInterval.lean`. The only axioms are `propext`, `Classical.choice` and `Quot.sound`; there is no `sorryAx`.
- **`audit_inventory.py`.**
  - The lakefile roots, the verifier's `MODULES` list and the 316 module files coincide, and the verifier's order respects imports.
  - Every one of the 1,272 `theorem` declarations has a `#print axioms` line.
  - There is no `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`, `opaque`, `extern`, `macro`, `syntax` or `elab`. The only `set_option`s are `autoImplicit false` and seven `maxHeartbeats`.
- **Job 39535999 (item 1).** `#print axioms` for `full_hamiltonian`, `same_evolution`, `Schedule.rational` and two probes gives the standard three axioms. The probes are `probe_schedule_rational` (every `Schedule L` forces L ∈ ℚ) and `probe_instance` (`full_hamiltonian` applied at L = 3/2, with α = 0 and β = z = w = 1).
- **Procedure.** The Viking procedure is a Lake build plus `lake env lean Audit*.lean`. It differs from `code/check_toda_lean.py`, which recompiles into a temporary directory and compares records. The Python verifier itself was not run, because Lean must not run on the editor's machine.
- **Gap.** `Schedule.rational` is a `def` with proof fields and has no line in any audit file. Job 39535999 printed its axioms. Optional fix: add `#print axioms Toda.Cylinder.Sine.Schedule.rational` to `AuditCommon.lean` (item 7a, E2).

## 3. Verdicts by handover item

| Handover item | Reviewer tag(s) | Verdict | Flaws |
|---|---|---|---|
| 1. Statement and normalization | `item1` | correct | rational L (§4.1) |
| 2. Free modes and subsequences | `item2a`, `item2b` | correct | wording (§4.4) |
| 3. Uniqueness test | `item3` | correct | quantifier wording at l. 778 (§4.4) |
| 4. Covariance comparison | `item4` | correct | three omitted conditions or steps (§4.4) |
| 5. Regrouping | `item5` | correct | notation (§4.4) |
| 6. Limit and closure | `item6` | correct | "refines" at l. 897 (§4.4) |
| 7. Book integration and attribution | `item7a`, `item7b` | consistent in substance; several exposition flaws | §4.1–4.3 |
| Dependency: abstract reconstruction chain (l. 533–585, 639–681) | `upstream_recon` | correct | wording at l. 550 and 554 |
| Dependency: stability and short-time comparison (l. 462–531) | `upstream_stab` | correct | optional (l. 498, 506) |

### Item 1. Statement and normalization (`item1`)

- **Unfolded statement.** `Schedule L` (`FreeContinuity.lean:11`) requires t_i → ∞, 0 < L and (w_i+2)/(t_i+1) = L, with N = t+1, M = w+2 and a = 1/N. "Refining" means only N_i → ∞; the meshes need not be nested.
  - `PositiveTimes`: operator-norm convergence along every index sequence f → ∞.
  - `GridLimit`: strong convergence, including at t = 0 and with varying vectors.
  - `Evolution`: U(0) = 1, the semigroup law for t ≥ 0, and joint continuity.
  - `hamiltonian` is minus the right derivative at 0 (U = e^{−tH}).
  - `dualPair` (`DualGraph.lean:17`), with [u,v] = ⟨u,Sv⟩, is the Krein adjoint relation. With a dense domain, graph equality is H = H^{[*]}.
  - The eigenvalue conjuncts are exactly "unit eigenvector" and "E₀ ≤ Re E among eigenvalues".
- **Normalization.** The row scalar is (e^{B_a}/Tr K^N)^{1/N}, the energy is −N log ρ(V_a), and the same per-step scalar serves every elapsed time.
- **Independent checks** (`normalization.py`, 33 PASS). On lattices up to N = 3 and 2 interior sites, with generic charges (T not self-adjoint):
  - e^B Tr T^N/Tr K^N = Ξ_a, computed three ways;
  - the chain freeShare ≤ scaledRadius^N ≤ ‖V_a‖^N ≤ Ξ^±;
  - at β = 0 (exactly solvable), the energies along `Schedule.rational` converge to E₀ = −Lz Σw − Σ_j log(1 − e^{−jπ/L}) for L = 3/2, 2/3 and 7/5.
- **No junk values.** log(scaledRadius) has a positive argument (`radius_bounds`). The basis-dependent `tr` is internal only. U at t < 0 is never read.
- **`background`.** Charges βα_j, activities zw_j, Wick factor exp(G_cyl(u,u)‖q‖²/2); the hypotheses enter only through ‖βα_j‖² < 4π.
- **Both trace routes are load-bearing, and the book attributes them correctly.** `TodaTransfer.transfer_vacuum` gives the lattice Krein structure and the leading eigenvalue. `CyclicTrace.trace_factor`/`cyclic_trace` give the thermal identity used in the stability bound.

### Item 2. Free modes and subsequences (`item2a`, `item2b`)

- **Free modes** (`item2a`; 67 PASS, plus 2 quadrature-resolution failures that `s2c_quadrature.py` resolves). Checked:
  - sine modes and ω_j = 2 arsinh sin(θ_j/2);
  - the completed square, with Kh = ρh and ρ = ∏(1−r_j)^d;
  - Gram matrix e^{u·v}, KC(u) = ρC(ru), and parity;
  - totality of coherent vectors;
  - the exact trace Tr K^N = ρ^N∏(1−r_j^N)^{−d}, to 3e-14, including the seam at N = 1, 2;
  - F_a → e^{dB_L}, and the free matrix elements;
  - operator-norm convergence at t > 0, and only strong convergence at 0.

  `free_evolution` (`FreeEvolution.lean:31`) matches the book.
- **Embeddings and selection** (`item2b`; 27 PASS). Checked:
  - the common occupation space and nested slices;
  - parity S, and A^k = eV^kp with A^0 = 1;
  - the multiplier bounds, continuity at zero for varying vectors, and free compactness;
  - the diagonal selection, including k − l = 0.

  The display at l. 722–725 involves a single limit, so no limits are interchanged. A rank-one counterexample shows that the parity argument is needed for the operator-norm upgrade. Square meshes exist for every rational L and for no irrational L.

### Item 3. Uniqueness test (`item3`; 61 PASS)

- **Why ζ = 1/2.** D(ζ) = e^{ζX}V_{a,0}e^{ζX} at R = 2, which `disc_rescale` matches.
- **Coefficients.** b_{i,l} = f^{(l)}(0)/(2^l l!) equals the ordered half-row sum divided by 2^l l!. This was checked exactly in a generic finite model and by FFT on the Gaussian row.
- **Cauchy bound.** |b_{i,l}| ≤ M2^{−l} with M independent of i and l.
- **Tannery.** The step uses `tendsto_tsum_of_dominated_convergence`.
- **Sampling.** `sample` = ⌊t/a⌋ + 1, checked in exact rational arithmetic.
- **Uniqueness.** It extends to all t ≥ 0 through totality, the semigroup law and the sub-subsequence principle.
- **Quantifiers.** One threshold n₀ serves all (W, u, v, l), as Lean states. The book sentence at l. 778 is ambiguous on this (§4.4).
- **Hypotheses.** `hamiltonian_of_orders` needs only `PositiveOrders` and the gas data.

### Item 4. Covariance comparison (`item4`; 85 PASS)

- **Green function.** Inverting the cylinder Laplacian, including N = 1 and 2, reproduces `spatial_green` and G_a to 4e-16.
- **Contraction.** C_a is the infinite-time contraction. Δ = G − C has numerator r^{N−h} + r^{N+h} over 1 − r^N, checked numerically and with sympy.
- **Mode bound.** The bound 2e^{−j/2L}/(1−e^{−1/L}) for ah ≤ 1/2 held in 2.18 million cases. The hypothesis ah ≤ 1/2 is needed: without it, Δ grows like log N.
- **Continuum limit.** The limit equals the sum over time images of the Dirichlet-strip Green function, to 1e-31, and the lattice values converge at O(a²).
- **Wick identity.** It holds exactly, including for two or three particles on one site; pairs are excluded by particle index.

### Item 5. Regrouping (`item5`; 55 PASS)

- **Four routes agree to 1e-11.** Brute force over ordered (half-row, site, species) choices, the multinomial expansion, Lean's `slabCoeff` recursion and the book's a^{2l}Σf_a, for k up to N − 1.
- **Coherent shift.** `slabLog` matches a direct simulation of the coherent shift on 40 random slabs.
- **Planted errors.** Four deliberate errors are detected: a flipped ket sign, endpoint weight 1, a G sum including i = j, and a Δ sum without its diagonal.
- **Signs.** The opposite bra and ket signs come from C(v) ∝ e^{i√κ v·Bx} and conjugate-linearity.

### Item 6. Limit and closure (`item6`; all final checks PASS)

- **Domination.** `slabRatio ≤ ratioCap` holds on 3,240 configurations, with a cap uniform in N; zero activities are handled multiplicatively.
- **Integrability.** The majorant is ∏d_i^{−γ} with γ = max‖q‖²/4π < 1. The worst singularity is a colliding pair, |x|^{−2γ}, which is integrable in two dimensions (coordinator re-derived).
- **Pointwise limits.** These hold at walls, near the seam and at collisions; the excluded slices are null.
- **Riemann sum.** It converges at O(a), and Richardson extrapolation matches the integral to 3e-5. A first run used a fixed tolerance and printed FAIL on the same data; the criterion was then changed, and both outputs are kept.
- **Premises.** `full_hamiltonian` → `hamiltonian_of_orders` → `all_positive` ← `positive_of_gas` ← `gas_of_densities` ← `all_densities` ← `densities_of_intervals` ← `intervals`, none of which has a hypothesis. No premise survives.
- **Interleaving.** `Interleave.lean` takes even indices from b and odd from c, and `same_evolution` holds for any gas with nonnegative activities and ‖q‖² < 4π.

### Dependencies (`upstream_recon`, `upstream_stab`)

- **Abstract chain** (`upstream_recon`; 20 PASS).
  - Collective compactness, strong convergence and Krein symmetry give operator-norm convergence. Counterexamples show that symmetry and collective compactness are both needed.
  - A compact limit is needed for the eigenvalue to persist (Kakutani shift counterexample).
  - A positive lower bound on d_i^{N_i} is needed (Volterra counterexample: a nonzero limit with spectral radius 0).
  - **E₀ is real because of lattice positivity, not Krein symmetry.** A Krein-symmetric generator can have a complex pair at the bottom of its spectrum.
  - Graph = `dualPair` is exactly Krein self-adjointness.
- **Stability** (`upstream_stab`; 102 PASS, plus 2 over-strict thresholds sized by `bessel_sentinel.py`). Checked:
  - the thermal identity, at N = 1 to 4, including the seam and two-component charges;
  - the chain ρ(K)^N/Tr K^N ≤ ρ(V_a)^N ≤ ‖V_a‖^N ≤ Ξ^±;
  - the stability bound ‖V_a^m‖ ≤ e^{Cma}, uniform as ∃C ∀k ∀n;
  - the phase/twist domination on the disc, and the Schwarz bound (2/R)e^{C_R ma}, through Mathlib's `Complex.dist_le_div_mul_dist_of_mapsTo_ball`.

  A negative control shows that the cylinder Wick factors are essential (l. 488). **The old `FAIL` in the interrupted attempt's `out_n24.txt` (trace 302.34 vs series 347.32) was coarse quadrature:** 24 Gauss–Hermite nodes reproduce 302.337365076495 exactly, and 240 nodes give 347.323626902, matching the series to 2e-11.

## 4. Flaws and proposed replacements

All flaws are in the exposition. Replacement texts are proposals: verify them again before integrating, and keep the Appendix E list in step. Fuller replacement texts are in each reviewer's `findings.md`.

### 4.1 Rational length (moderate; `item1`, `item2b`, `item2a`; coordinator verified)

`thm-subsequence-vacuum` (l. 707) says "spatial interval at length $L>0$". Its square meshes with a_i = 1/N_i and N_{x,i}a_i = L exist only for rational L. Lean proves this (`probe_schedule_rational`, job 39535999). Rationality appears only after the proof (l. 731), as an existence remark, and nothing says irrational L is excluded. The same omission appears in:
- `thm-full-vacuum`, through l. 885;
- E-original-results.qmd:62;
- 45-twelve-gaps.qmd:65;
- 48:438;
- 50-unitarity.qmd:89, 109, 125 and 133.

No text claims a construction at irrational L.

- l. 707: "Fix the Wick reference circumference at one and the spatial interval at a rational length $L>0$. Square meshes of spacing $a=1/N$ fit this cylinder only when $L=N_x/N$ is rational."
- l. 731: "Square meshes of the stated kind exist exactly when $L=p/q>0$ is rational."
- E:62: "at fixed rational spatial length". In 45:65 and 48:438, add "and rational spatial length".
- Optional, inferred and not checked in Lean: a scaling (P, L, a, z) → (1, L/P, a/P, zP²) would extend the result to any circumference with rational aspect ratio.

### 4.2 Scope statements in other chapters (`item7a`; coordinator verified the starred items)

- **Gap-map figure (medium; build and exposition)\*.** 45:79–80 now begin "proved on the lattice", wording introduced in `312b953`. The classifier at `code/figures/ch45_f33_gap_map.py:41–46` does not recognise it, so a rerun reports FAIL and raises KeyError at l. 68. The stored SVG (last regenerated at `61a4626`) and the fig-alt at 45:72 ("the rest green") still show H4/H5 as closed.
  - The reviewer recommends **partly closed** (orange). The continuum results hold only for β² < 2π, in finite volume and with the site-by-site Wick coupling. They are not identified with continuum correlations, and they rest on H3, which is itself orange.
  - Proposed cells, in `item7a/findings.md` §F:
    - `| H4 | … | partly open: closed on the lattice (@thm-krein-transfer); … for $\beta^2<2\pi$, in finite volume with site-by-site Wick ordering, a closed, densely defined Krein self-adjoint continuum Hamiltonian on every refining sequence of square meshes (@thm-full-vacuum); $2\pi\le\beta^2<\beta^2_{\rm UV}$, identification with the continuum correlations and infinite volume open |`
    - the H5 row likewise.
  - The fig-alt should end "Row H11 is red, H1, H2 and H8 are green, and the rest are orange."
  - The editor then reruns the figure script. Alternative: add "proved on the lattice" to the classifier tuple. The SVG and the alt text must change either way. **This is an editorial decision.**
- **H5 row omits β² < 2π (medium)\*.** 45:80 reads as covering the whole window; the H4 row states the bound.
- **No mention of the unchecked status (medium).** No sentence outside App. E:3 flags the two new theorems as unrefereed (45:65, 45:79–80, 48:438, 50:89/109/125/133, E:62). The Notes at 48:916 cover only "the window results". If the editor counts this Claude pass as the independent referee pass, the flags are unnecessary for these two theorems, but the dependency on `thm-below-2pi` (§7) should then be mentioned. Otherwise, add "awaiting independent check" as `item7a` A2 proposes.
- **Outlook not updated (medium)\*.** `git diff fc73246 3c8b285 -- outlook` is empty. Open problem 1 (51:46) omits the Hamiltonian result and what it leaves open. Proposed addition: "For $\beta^2<2\pi$ a finite-volume continuum Hamiltonian exists along every refining sequence of square meshes (@thm-full-vacuum). Open are its extension to $2\pi\le\beta^2<\beta^2_{\rm UV}$, the identification of the continuum correlation functions with thermal traces of this Hamiltonian, which needs trace or insertion estimates beyond operator-norm convergence, and the simplicity of its vacuum."
- **50:125, criterion C3 (low)\*.** It omits "Krein self-adjoint", although (C3) (`part1-background/04-non-hermitian.qmd:152`) asks for self-adjointness for an indefinite form.
- **45:65 (low)\*.** "along the full sequence of refining square meshes" should read "every refining sequence".
- **Coupling profile (low).** The Hamiltonian uses the site-dependent Wick factors (48:478; `Thermal.lean:17–20`), that is, a coupling that vanishes at the walls (47:77). 45:65, 45:79–80, 50:125 and E:62 omit this.
- **48:506 (low)\*.** "Hence $\Xi_a^{\pm}$ converges" applies `thm-below-2pi`, which is stated "for every affine algebra" (47:221), to the split gas, which is not an affine-root gas. The step is valid: the proof uses only ‖q‖² < 4π, and `Toda.NN.Grid.finite_volume` takes arbitrary vectors with ‖α‖² ≤ 2. Say so in one sentence.
- **Ch. 48 introduction (low).** 48:3–9 mention only the window results. Add a learning goal and a sentence on `sec-time-limit`.
- **`code/README.md:85` (low).** "conditional continuum Hamiltonian and vacuum" reads stale; name the two theorems.
- **Lean names (low).** `hamiltonian_subsequence` (`SubsequenceToda.lean:24`) and `Schedule.rational` (`SubsequenceToda.lean:52`) are not named at 48:731. The module guide's opening (`lean/toda_lattice/README.md:1–29`) does not point to `FullHamiltonian.lean`, and about 20 modules cited in ch. 48 are not listed in the guide.

### 4.3 Prior art and attribution (`item7b`)

- **47:356 (minor; coordinator verified from the paper's title).** It credits Benfatto–Gallavotti–Nicolò, "On the massive sine-Gordon equation in the first few regions of collapse", with sine-Gordon *below* the first threshold. They treat 4π < β_SG² < 8π, above it; Part I gets this right (03:182). Replacement: "… is due to Fröhlich [-@frohlich1976]; Benfatto, Gallavotti and Nicolò [-@benfatto1982] and Nicolò, Renn and Steinmann [-@nicolo1986] treat the regions of collapse above it with counterterms."
- **48:916 Notes silent on prior art (moderate).** The nearest work is:
  - Guillarmou–Kupiainen–Rhodes (`guillarmou2025`): compactified imaginary Liouville for |q|² < 4π in the book's normalization, whose semigroup generator "is not self-adjoint but it has discrete spectrum and non-trivial Jordan blocks";
  - Yao (`yao2026`): the extension to Toda CFT;
  - Trotter (Pacific J. Math. 8 (1958) 887): the approximation of a semigroup by powers on approximating spaces under a stability bound;
  - Jakóbczyk–Strocchi (CMP 119 (1988) 529): Euclidean reconstruction without positivity.

  None anticipates `thm-full-vacuum`. A proposed Notes paragraph is in `item7b/findings.md` §F1 and needs bib keys `trotter1958` and `jakobczyk1988`. **These quotations were not re-read by the coordinator.**
- **E:62 originality includes sine-Gordon (minor to moderate; unclear).** For a₁⁽¹⁾, β² < 2π is β_SG² < 4π, the classical Wick-ordered range with a Hermitian potential (Fröhlich 1976; Fröhlich–Seiler 1976; Fröhlich–Park 1977). Whether a Hamiltonian on a Dirichlet interval specifically is in that literature was not settled, because the Erice and Helv. Phys. Acta texts were inaccessible. Suggest restricting the novelty claim to non-Hermitian potentials (rank ≥ 2).
- **48:438 "whole ultraviolet window" (optional).** It is correct under the book's definition. Sine-Gordon is known with counterterms up to β_SG² < 8π (Dimock–Hurd 1993; Nicolò–Renn–Steinmann 1986).
- **No prior art found** in the editor's own papers (41 on the arXiv), nor any earlier Hamiltonian or vacuum for imaginary-coupling affine Toda with Dirichlet walls. The search was not exhaustive.

### 4.4 Minor wording points (all verified in the text unless marked)

- **l. 778, quantifier order (`item3` F1).** As written, n₀ may depend on (l, u, v), and that reading does not suffice. Replacement: "It suffices that there is $n_0$ such that, for every $n\ge n_0$ and $t=1/(n+1)$, every $l\ge1$ and every such pair $u,v$, the $b_{i,l}$ converge as $i\to\infty$."
- **"Refining sequence" is never defined** (l. 506, 639, 660, 707, 897; `item3` N1, `item6` E1, `upstream_stab` E2). Lean requires only N_i → ∞, not nesting. Add at first use: "a sequence of square meshes with $a_i\to0$, not necessarily nested". At l. 897: "The interleaved sequence still has $N_i\to\infty$, so it is again a refining sequence in the sense above."
- **l. 833 (`item4`).** The step Nω_j ≥ j/L is omitted. Replacement: "Indeed $\omega_j\ge j/M$ gives $2/(M\kappa_j)\le 1/j\le1$ and $N\omega_j\ge j/L$. Since $N-h\ge N/2$ and $N+h\ge N$, the two powers in the numerator are at most $e^{-j/(2L)}$ and the denominator is at least $1-e^{-1/L}$."
- **l. 834 and 848 (`item4`).** Add "with $ah\le1/2$" (respectively "eventually $ah_{ij}\le1/2$"), the hypothesis that `delta_limit` and `imageLog_limit` require.
- **l. 554 (`upstream_recon`).** "Thus $E_0$, which is real because $\rho>0$, is minimal in real part among the eigenvalues."
- **l. 550 (`upstream_recon`).** "The limit operator is compact, as a norm limit of the compact $B_i$, so $r$ is an eigenvalue."
- **l. 775 (`item3` F2, not re-checked).** "Since $D_i(1/2)=V_{a_i}$, we have $f_i(1/2)=\langle C(u),A_i^{k_i}C(v)\rangle=\sum_{l\ge0}b_{i,l}$."
- **l. 782 (`item3` F3, not re-checked).** "takes the positive-order limits as its hypothesis `PositiveOrders`. We prove them below."
- **l. 707 (`item2b` F2, not re-checked).** Name the powers, "the embedded powers $A_i^k=e_iV_{a_i}^kp_i$ ($A_i^0=1$) on the occupation space $\mathcal H$", and add "The subsequence may depend on the charges and activities."
- **l. 859 (`item5`).** "first gap" is undefined. Replacement: "If $h_i>k$, read $D_{k-h_i}$ as $D_0$; the corresponding weight $\eta_k(h_i)$ vanishes."
- **l. 876 (`item5`, not re-checked).** State that the Wick factor of a row activity is the same on every row.
- **Overloaded symbols** (`item2a`, `item2b`, `item5`, `item7a`).
  - Verified: ρ at 603 against 552/576/654; p_i at 773 against 855.
  - Not re-checked one by one: C (506, 689, 605–620); D (523, 576, 648, 715, 791, D_h); κ (424, 603); f (three meanings); z (sites and activity scale); B; C_a (46:28 against 48:812).
  - Suggested: s_i for shifts, Λ_h for the propagation, 𝒟 for the dense set, and Γ_a or an explicit G_a(0;x,x) = C_a(u,u) for the open contraction.
- **Optional (`upstream_stab` E1; coordinator re-derived).** At l. 498, ‖T_a‖ ≤ ‖A‖ is in fact an equality, since T_a*T_a = U*A²U.

## 5. Recommendation for the labels

| Statement | Recommendation |
|---|---|
| `thm-subsequence-vacuum` (l. 704) | Keep **[Theorem]** after stating rational L (§4.1) |
| `thm-full-vacuum` (l. 882) | Keep **[Theorem]** after stating rational L |
| Appendix E l. 62 | Keep **[Theorem]**; add rational L and the coupling profile; restrict the novelty claim (§4.3) |

Both labels were set by Codex without an independent pass. If this Claude pass is accepted as that pass, note in the PR description that it is not model-diverse (AGENTS.md "Changing a label"). No PR exists yet for `codex/toda-lattice-lean`.

## 6. Earlier milestones and dependencies that were independently checked

- **Checked here:**
  - the abstract reconstruction chain (`Blocks` … `WickHamiltonian`, l. 533–585 and 639–681);
  - stability and short-time comparison (l. 462–531), including the thermal identity, which ties `CyclicTrace` (the Tau Ceti trace argument) to the stability bound;
  - free modes, exact free normalization and free evolution (l. 587–637 and 735–767);
  - the statement-level use of `transfer_vacuum`.
- **Not checked here:** lattice existence and positivity (`Cylinder.lean`, `TodaLattice.lean`), Newton and nearest neighbours (`MilestoneII.md`), the ultraviolet threshold, and the reflected correlations of ch. 46–47. These enter only as inputs, through `transfer_vacuum`, `Pair.vacuum`, `below_two_pi`/`square_limit`/`signed_limit` and `nearest_neighbour_integral`.

## 7. Claims not checked in this pass

- **The printed proof of `thm-below-2pi`** (ch. 47) and the Lean statements `Toda.NN.below_two_pi`, `Grid.square_limit` and `OS.signed_limit`. Both Hamiltonian theorems use them for the convergence and boundedness of Ξ^±. They are formalized and audited, but 45:78 marks the printed proof "awaiting independent check".
- **The nearest-neighbour integral bound** (`nearest_neighbour_integral`, `step_bound`, `integral_bound`) behind the majorant in `dominated_slab`. It was tested numerically through the Riemann-sum convergence (`item6`) but not proved independently.
- **The internals of several Lean lemmas,** read at statement level only:
  - `transfer_vacuum` and `Pair.vacuum` (the lattice Perron property);
  - `gram_compare`, `radius_compare`, `potential_bound` and `disc_bound`;
  - `PacketTotal`/`VertexTotal` (Fourier uniqueness) and `GramIsometry`;
  - `SineResolution`;
  - `shift_coherent`, `reference_state` and `test_inner`, which were derived by hand only.
- **The Python verifier** `code/check_toda_lean.py`: not run, by rule.
- **Rendering of the book and of a regenerated gap-map SVG.**
- **Literature.** The full texts of the Fröhlich Erice lectures, Fröhlich–Seiler, Fröhlich–Park, Albeverio–Høegh-Krohn, Hofmann and Yngvason were not read, nor were the editor's papers that are not on the arXiv. The coordinator did not re-read the quotations from Guillarmou–Kupiainen–Rhodes, Trotter or Jakóbczyk–Strocchi.
- **Inferences not proved in Lean:**
  - compactness of U(t) makes "minimal among eigenvalues" equal to min Re σ(H);
  - E₀ is the same for every sequence (this follows in one line from `same_evolution`);
  - the circumference-scaling remark of §4.1.

## 8. Evidence index

Scripts and outputs are in `briefs/toda_ix_claude_scripts/<tag>/`, with each reviewer's `findings.md`. Counts are from the final `.out` files.

| Tag | Main scripts | Result |
|---|---|---|
| `build` | `compare_log.py`, `audit_inventory.py` | all records identical; inventory complete |
| `item1` | `normalization.py`, `ProbeItem1.lean`, `viking_39535999.log` | 33 PASS, 0 FAIL; probe COMPLETED |
| `item2a` | `s1_symbolic`, `s2b_brute`, `s2c_quadrature`, `s3_trace_bounds`, `s4_continuum`, `s5_totality` | 67 PASS; 2 FAIL = quadrature resolution (resolved by `s2c`) |
| `item2b` | `check_multipliers`, `check_selection`, `check_free_limit` | 27 PASS, 0 FAIL |
| `item3` | `s1_jet_algebra`, `s2_gauss_slab`, `s3_sample_times` | 61 PASS, 0 FAIL |
| `item4` | `v2/check1_green` … `check5_wick` | 85 PASS, 0 FAIL |
| `item5` | `r5_toy_taylor`, `r5_regroup` | 55 PASS, 0 FAIL |
| `item6` | `lattice.py`, `ratio_bound_check`, `pointwise_limit`, `riemann_integral` | all PASS (first Riemann run with a fixed tolerance kept for the record) |
| `item7a` | `conventions_check`, `gap_map_check`, `check_paths`, `label_diff` | conventions 14 PASS; gap map 2 FAIL (real, §4.2); paths 3 FAIL (artifacts) |
| `item7b` | none (literature) | – |
| `upstream_recon` | `toy_chain` | 20 PASS, 0 FAIL |
| `upstream_stab` | `diag_A`, `stab_check3`, `bessel_sentinel`, `free_trace_check` | 105 PASS; 2 FAIL = over-strict truncation thresholds (sized by `bessel_sentinel`) |

## 9. Findings rejected by the coordinator

- **`item2b` F3 (withdrawn at integration: the rejection was wrong; see Integration).** It claimed that l. 685 says the slices are "nested in order of increasing spatial width". That phrase does not occur at l. 683–690 or anywhere in the chapter.
- **The three `check_paths` FAILs of the interrupted attempt** are artifacts:
  - `GasLimits` is a `def` (`SlabCoefficient.lean:61`), so it has no audit line by design;
  - `hamiltonian_of_orders` at l. 797 has its file cited at l. 782;
  - `out/qsign/` at 49:255 is relative to `code/sectors/` and exists.

## Integration

Integrated on 15 December 2026 by Claude Opus 5.5, in the session that coordinated the second half of the review. This Claude pass counts as the independent referee pass for `thm-subsequence-vacuum` and `thm-full-vacuum`, so their [Theorem] labels are kept. The pass is not model-diverse. No label was changed, and no "awaiting independent check" flag was added to the two theorems. The Notes, Appendix E and the Outlook now say that both rest on `thm-below-2pi`, whose printed proof is still flagged at 45:78.

**Correction to §9.** The coordinator's rejection of `item2b` F3 was wrong. Line 48:685 does end with "nested in order of increasing spatial width". The grep used for the rejection required 60 characters after the match, and the phrase ends the line. F3 is verified and integrated below.

Each item was checked against the text at the integration commit, matched by content, not by line number.

| Item (section) | Verdict | How checked | Change |
|---|---|---|---|
| Rational length (4.1) | verified | `Schedule L` in `FreeContinuity.lean:11` forces (w+2)/(t+1) = L; `probe_schedule_rational`, job 39535999 | 48: statement of `thm-subsequence-vacuum` says "a rational length"; the remark after the proof says meshes exist exactly when L is rational and that the theorem says nothing at irrational L. Also 48:438, 45:65, H4/H5 rows, 50:89, 109, 125, 133, E:62, Outlook, `lean/toda_lattice/README.md` |
| Scaling to other circumferences (4.1, optional) | not integrated | inferred, not checked in Lean | none |
| Gap-map figure, H4/H5 rows (4.2) | verified, modified | read `code/figures/ch45_f33_gap_map.py:41–46`; rows now begin "partly open", which the classifier recognizes | 45: H4 and H5 rows rewritten, with β² < 2π, rational length, Wick profile and what is open; fig-alt; SVG regenerated (6 PASS). Orange rather than green is an editorial choice |
| H5 omits β² < 2π (4.2) | verified | read the row | H5 row |
| Unchecked status (4.2) | modified | see the paragraph above | dependency on `thm-below-2pi` stated in 48 Notes and E:62 |
| Outlook (4.2) | verified, modified | `git diff fc73246 3c8b285 -- outlook` empty | 51:46, open problem 1: the Hamiltonian result and its open parts (window, simplicity of the vacuum, thermal traces) |
| 50:125, Krein self-adjoint (4.2) | verified | (C3) in `04-non-hermitian.qmd:152` | 50:125 |
| 45:65, "every refining sequence" (4.2) | verified | read | 45:65, which also names the window as open |
| Coupling profile (4.2) | verified | 48:478, `Thermal.lean:17–20` | 48:438, 45:65, H4 row, E:62 |
| 48:506, split gas (4.2) | verified | `Toda.NN.Grid.finite_volume` (`FiniteVolume.lean:41–50`) takes arbitrary `α : J → Field R` with ‖α j‖² ≤ 2 | 48:506, one sentence, with the definition of a refining sequence |
| Ch. 48 introduction (4.2) | verified | read 48:3–9 | learning goal and one sentence |
| `code/README.md:85` (4.2) | verified | read | names `thm-subsequence-vacuum` and `thm-full-vacuum`; "conditional criterion" |
| Lean names at 48:731 and module guide (4.2) | verified, modified | `SubsequenceToda.lean:23, 52` | 48:731 names `hamiltonian_subsequence` and `Schedule.rational`; README opening points to `FullHamiltonian.lean`. The roughly 20 unlisted modules were not added to the guide |
| 47:356 attribution (4.3) | verified | BGN and NRS titles in `references.bib` ("first few regions of collapse", "all regions of collapse"); Part I 03:182 | 47:356 |
| 48 Notes, prior art (4.3) | modified | GKR and Jakóbczyk–Strocchi read from the PDFs the editor supplied (see below); Yao's abstract; Trotter's bibliographic data only | 48 Notes: Trotter, Jakóbczyk–Strocchi, GKR, Yao; novelty for non-Hermitian potentials; new keys `trotter1958`, `jakobczyk1988` |
| E:62 originality (4.3) | verified, modified | for a₁⁽¹⁾ the potential is real and β² < 2π is the classical range [@frohlich1976] | E:62 and 48 Notes restrict novelty to non-Hermitian potentials |
| 48:438 "whole ultraviolet window" (4.3, optional) | not integrated | correct under the book's definition | none |
| l. 778 quantifier (4.4, `item3` F1) | verified | Lean: one n₀ for all (W, u, v, l); one threshold is needed since uniqueness at a time uses all l, u, v | rewritten, with one sentence on why |
| Refining sequence undefined (4.4) | verified | Lean requires only N_i → ∞ | defined at its first use (48:506); 48:899 interleaving sentence |
| l. 833 (4.4, `item4`) | verified | Nω_j ≥ N j/M = j/L since ω_j ≥ j/M and M = LN | missing steps added |
| l. 834, 848 (4.4, `item4`) | verified | `delta_limit`, `imageLog_limit` hypotheses as reported; the mode bound above needs ah ≤ 1/2 | "with ah ≤ 1/2"; "when, in addition, …" |
| l. 554 (4.4) | verified | Krein self-adjoint operators can have conjugate pairs; reality from ρ > 0 | rewritten |
| l. 550 (4.4) | verified | the norm limit of compact operators is compact | rewritten |
| l. 775 (4.4, `item3` F2) | verified | 48:526 gives D(1/R) = V_a, and R = 2; e_i V^k p_i = A_i^k by the statement of `thm-subsequence-vacuum` | rewritten |
| l. 782 (4.4, `item3` F3) | verified | `hamiltonian_of_orders` takes `(ho : b.PositiveOrders …)` (`OrderHamiltonian.lean:13`) | rewritten |
| l. 707 (4.4, `item2b` F2) | verified | read | powers named; dependence of the subsequence stated |
| l. 685 (`item2b` F3) | verified (see the correction above) | the slices are indexed by N_x − 1 interior sites | "in order of increasing number N_x − 1 of interior sites" |
| l. 859 (4.4, `item5`) | verified | read: "first gap" undefined | rewritten |
| l. 876 (4.4, `item5`) | verified | G_a(0;x,x) is invariant under time translation on the periodic cylinder | one sentence |
| ρ at 603 (4.4) | verified | one mode: √(λ_j r_j) = 1 − r_j | ρ given explicitly and identified with ρ(K) = ‖K‖ |
| p_i at 773 against 855 (4.4) | modified | read | one clause at 855 instead of a rename, since s_i is used for continuum times at 895 |
| 𝒟 for the dense set (4.4) | verified | read | renamed at 716, 720 |
| C_a at 46:28 against 48:812 (4.4) | verified | read | one sentence distinguishing them, and G_a(0;x,x) = C_a(u,u) |
| Other overloaded symbols (4.4) | not integrated | each symbol is defined locally; renaming risks new errors | none |
| ‖T_a‖ equality at l. 498 (optional) | not integrated | correct but not needed | none |
| `#print axioms Schedule.rational` in an audit (§2) | not integrated | needs a Lean rerun; job 39535999 printed its axioms | none |

**Follow-up on the literature (same day).** The editor supplied both papers that the first integration could not read.
- **Guillarmou–Kupiainen–Rhodes**, Commun. Am. Math. Soc. 5 (2025), §2.3, Remarks (1) after Theorem 2.1: the generator of the semigroup of annuli "is not self-adjoint but it has discrete spectrum and non-trivial Jordan blocks", followed by "This will be studied in a forthcoming work". The Notes therefore say they *announce* the spectral statement. §1.4 gives the Hamiltonian as "a generator of dilations in a canonical Hilbert space". Their GMC is ε^{−β²/2}e^{iβX_ε}, so X has covariance log 1/|x−y| and X = √(2π)φ in the book's normalization; their β² < 2 (§2, "restricted to 0 < β² < 2") is ‖q‖² < 4π, as the Notes say. The earlier phrase "on closed surfaces" was wrong, since Segal's axioms glue surfaces with boundary circles, and was removed.
- **Jakóbczyk–Strocchi**, Commun. Math. Phys. 119 (1988) 529–541. Theorem 2.1: Schwinger functions satisfying OS1, OS2 and OS4, without OS positivity, give a non-degenerate Hermitian inner product and "a semigroup P(t), t > 0 of ( , )s-symmetric operators". Theorem 4.2 adds a Hilbert majorant and a metric operator under OS3′. The closing remark says the semigroup is in general not contractive. The paper is axiomatic, constructs no model and says nothing about the spectrum. It is cited in the Notes as the axiomatic counterpart of @sec-reflected-kernel and @sec-time-limit. The DOI 10.1007/BF01218343, which the PDF does not show, was supplied by the editor.

Checks after the edits: `python3 check-refs.py` passes; `./render-scratch.sh` (HTML) renders with no unresolved references; `code/figures/ch45_f33_gap_map.py` gives 6 PASS. The 29 reviewer scripts in `toda_ix_claude_scripts/` were rerun from there, one at a time with a 2 GiB cap. Every script reproduces its recorded PASS/FAIL counts. The only FAILs are the ones already explained: the two quadrature-resolution checks of `item2a/s2b_brute.py`, which `s2c_quadrature.py` resolves, and the two over-strict truncation thresholds of `upstream_stab/stab_check3.py`, sized by `bessel_sentinel.py`.

