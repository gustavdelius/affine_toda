# Checkpoint · Claude review of the Part IX Lean proofs (handover `briefs/toda_ix_claude_handover.md`)

Written 15 December 2026 by Claude Fable 5.2 for the agent that takes over. **No verdict has been given yet.** The review is incomplete: only the build and audit check is finished. No report has been written and nothing is committed.

## State of the worktree

- Worktree `/home/gustav/Git/affine_toda/.claude/worktrees/pr32-paper-lean-review-13bc09`, branch `claude/toda-ix-handover-review-bd2a22`, fast-forwarded to `25c8eb8` (the handover commit; it differs from the reviewed snapshot `3c8b285` only in `briefs/`). Work here, not in the Codex worktree.
- Uncommitted: `AGENTS.md` (the editor asked for the two quota-based bullets under "Running agents" to be removed: "Concurrency…" and "Every agent prompt says 'Do not spawn subagents'…"), this checkpoint, and `briefs/toda_ix_claude_scripts/`. Untracked `defect-integrability/` and `lean/.lake/` were there before and are not part of this task.
- The editor authorised subagents for this review ("use as many as you like"), overriding the handover's "Do not spawn subagents".
- Scratch (git-ignored, survives restarts): `referee_scratch/toda_ix_claude/<tag>/`. Shared reviewer instructions: `referee_scratch/toda_ix_claude/COMMON.md` (copy in `briefs/toda_ix_claude_scripts/COMMON.md`).

## Done: build and audit (handover section "Reproduce on Viking")

- Viking job **39535618**, submitted from this worktree's `lean/toda_lattice` at `25c8eb8` (snapshot SHA256 `4ad681d5…0092`, 350 files). Log: `/home/gustav/Git/affine_toda/referee_scratch/viking/logs/39535618.log`.
- It was a **clean project build**: the log says "Module removed or moved, starting a clean project build", 316 modules built from source, none replayed; build 5 min 50 s, job 8 min, exit code 0, Lean 4.36.0.
- `briefs/toda_ix_claude_scripts/compare_log.py <log>` (run from the worktree root): all 29 audit outputs are byte-identical to the committed `audit*.txt` records, names in file order, 1,272 distinct theorems, 84 in `AuditInterval.lean`, axioms only `propext`, `Classical.choice`, `Quot.sound`, no `sorryAx`.
- `briefs/toda_ix_claude_scripts/audit_inventory.py` (run from `lean/toda_lattice`): lakefile roots = verifier `MODULES` = the 316 module files; verifier order respects imports; every one of the 1,272 `theorem` declarations in the modules has a `#print axioms` line (no omitted declaration); no `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`, `opaque`, `extern`; no `macro`/`syntax`/`elab`; the only `set_option`s are `autoImplicit false` and seven `maxHeartbeats`.
- Not done: `code/check_toda_lean.py` itself was not run (it recompiles locally; Lean must not run on this machine). The Viking procedure is a Lake build plus `lake env lean Audit*.lean`, which is a different procedure from the Python verifier; say so in the report.
- **Viking is unreachable since the restart** (SSH master dead). It is needed only for optional Lean probes. The editor must rerun `~/Git/affine_toda/referee_scratch/viking/connect` if any are wanted.

## Partly done: item 1 (statement), read by the coordinator, not yet written up

Read directly in the Lean source, to be rechecked and cited with line numbers in the report:

- `Schedule L` (`FreeContinuity.lean:11`): `t w : ℕ → ℕ`, `t → ∞`, `0 < L`, `(w i + 2) * dt (t i) = L` with `dt n = 1/(n+1)`. So N = t+1, M = w+2, a = 1/N, Ma = L. "Refining" means only N_i → ∞ (no monotonicity or divisibility). L = M/N is forced rational; for irrational L the type is empty and the theorems are vacuous. The book's `thm-subsequence-vacuum` says "length L > 0" (ch. 48 line 707) and mentions rational L only after the proof (line 731): check whether the statement should say rational.
- Steps: `lifted e p A = e ∘ A ∘ p`; `normalizedStep = rowScale • rowStep`, `rowScale = scaleFactor^(1/N)`, `scaleFactor = exp(Σ activities)/freeTrace`; `scaledRadius = rowScale * spectralRadius(rowStep)`; energy `-(t i + 1) * log(scaledRadius)`. This matches the book's V_a = (e^{B_a}/Tr K^N)^{1/N} T_a. Powers are powers of the embedded operator on `H R` (zeroth power = identity).
- `background α β z w` = `vacuum (toda α … β z w)`: charge `β • α j`, activity `z * w j`; Wick factor `exp(C u u ‖q‖²/2)` with the periodic lattice Green function `green m.T m.W`.
- `PositiveTimes`: operator-norm convergence of `A (f j)^(k j)` to `U t` for every `f → ∞`, every positive `k j` with `k j * dt → t > 0`. `GridLimit`: strong convergence with varying vectors, including t = 0. `Evolution`: `U 0 = 1`, semigroup on t ≥ 0, joint sequential continuity.
- `hamiltonian U` is the `LinearPMap` whose graph is `{(x,y) | HasDerivWithinAt (fun t => U t x) (-y) (Ici 0) 0}` (`Hamiltonian.lean`), i.e. U(t) = e^{-tH}. `dualPair U S y z := ∀ (x,w) ∈ graph, ⟪w, S y⟫ = ⟪x, S z⟫` (`DualGraph.lean:17`), so the conjunct `(x,y) ∈ graph ↔ dualPair U S x y` is genuine Krein self-adjointness (graph of H = graph of its Krein adjoint), given a dense domain.
- `H R` = closure of the union of the slice images in an ambient ℓ² (`CommonRows.lean:13–15`).
- `full_hamiltonian` = `hamiltonian_of_orders` applied to `all_positive`; `all_positive ← positive_of_gas ← gas_of_densities ← all_densities ← densities_of_intervals ← intervals` (`DensityLimit.lean`). `same_evolution` = `grid_unique` with `(b.interleave c).all_densities g`; `interleave` takes even indices from b, odd from c (`Interleave.lean`). No leftover hypothesis was seen at this level.

## Not done: the eleven review items

Eleven subagents were launched and all stopped after about ten minutes (machine restart, then the usage limit). **None wrote `findings.md`.** Their partial scripts and outputs are in `referee_scratch/toda_ix_claude/<tag>/` (242 PASS lines in total so far). Treat these as leads only and rerun or rewrite them. Their transcripts belong to the previous session and probably cannot be resumed from a new one, so relaunch the items (COMMON.md plus the task below is a sufficient brief).

Outputs that contain FAIL lines and have **not** been analysed (script bug or real finding unknown): `item7a/check_paths.out`, `item7a/gap_map_check.out`, `upstream_stab/out_n24.txt`.

| tag | scope (book lines are in `part9-foundations/48-continuum-window.qmd`) | handover item |
|---|---|---|
| `item1` | Lean statement of `full_hamiltonian`, `same_evolution` vs `thm-subsequence-vacuum` (704) and `thm-full-vacuum` (882); normalization; vacuity; rational L; which of `TodaTransfer.lean` / `CyclicTrace.lean` the chain uses | 1 |
| `item2a` | free modes and exact normalization (587–637, 735–767); `SineModes` … `FreeHeat`, `FullModes`, `ExactHeat`, `HeatLimit`, `FreeEvolution` | 2 |
| `item2b` | embeddings, free continuity and compactness, selection, proof of `thm-subsequence-vacuum` (683–733); `CommonRows` … `SubsequenceToda`; the case k_i − l = 0 and the order of limits in the display at 722–725 | 2 |
| `item3` | fixed-order uniqueness test (769–799): why ζ = 1/2, the 2^{-l}/l!, Cauchy bound, Tannery, totality, semigroup extension; `DiscOrders` … `OrderHamiltonian`, `Slab*.lean` | 3 |
| `item4` | covariance comparison (801–849): invert a small cylinder Laplacian including N = 1, 2; Δ = G − C; bound for ah ≤ 1/2; limit; Wick identity with two particles on one site; `SpatialGreen`, `ShiftCov`, `ImageIdentity`, `DeltaLimit`, `ImageWick` | 4 |
| `item5` | regrouping (851–878): coherent shift recursion, bra/ket signs, multiplicities 1,2,…,2,1, a^{2l}, 1/l!, species sum; `SlabChange`, `OrderedSum`, `WickDensity`, `IntervalSum`, `RowCount` | 5 |
| `item6` | limit and closure (880–902): domination in `RatioBound`, null sets, seam, a.e. limits, no surviving premise in `full_hamiltonian`, `Interleave` | 6 |
| `item7a` | book consistency: H4/H5 rows and summary of ch. 45, H1–H5 paragraph of ch. 48, C2/C3 and vacuum of ch. 50, Appendix E; [Theorem] labels of both theorems; cited Lean paths and theorem names exist; `python3 check-refs.py` | 7 |
| `item7b` | prior art and attribution (Fröhlich; Fröhlich–Seiler; Benfatto–Gallavotti–Nicolò; Dimock–Hurd; imaginary Liouville of Guillarmou–Kupiainen–Rhodes; Krein-space OS reconstruction; the editor's papers); Notes of ch. 48 (914–916) | 7 |
| `upstream_recon` | abstract chain (533–585, 639–681): generator, Krein self-adjointness, spectral maximality, single-sequence and small-coupling criteria; `Blocks` … `WickHamiltonian` | dependency |
| `upstream_stab` | stability and short-time comparison (462–531): the chain ρ(K)^N/Tr K^N ≤ ρ(V_a)^N ≤ ‖V_a‖^N ≤ Ξ^±, Schwarz-lemma bound 2/R; `StableSteps`, `RadiusBounds`, `PhaseGas`, `PhaseOrder`, `ShortTime`, `Thermal` | dependency |

## Remaining plan

1. Relaunch or carry out the eleven items (each: independent derivation or own script, verdict correct / wrong / unclear, file and line, replacement text for errors, list of what was not checked).
2. Verify every reported flaw yourself before it enters the report (AGENTS.md Rule 1).
3. Write `briefs/toda_ix_claude_report.md`: date, model, reviewed SHA `3c8b285`, actual snapshot `25c8eb8`, Viking job 39535618; verdict per handover item; a recommendation for the label of each of `thm-subsequence-vacuum` and `thm-full-vacuum`; unchecked claims; which earlier milestones were independently checked (so far none beyond the build). If the reviewers are Claude models only, say in the header that the pass is not model-diverse.
4. Copy reviewers' scripts to `briefs/toda_ix_claude_scripts/`, add the report to `briefs/README.md`, and commit only when the editor asks.

## Session 2 (Claude Opus 5.5, 15 December 2026)

- Viking SSH master is running again (checked with `ssh -O check`).
- Relaunching the eleven items in waves of at most four subagents (memory cap 2 GiB per Python process, one BLAS thread), per the memory note on local limits.
- Wave 1 launched: item1, item4, item5, item7b.
- Triage of the old item7a FAILs (coordinator, verified by reading): (a) REAL: ch. 45 rows H4/H5 begin "proved on the lattice", which `code/figures/ch45_f33_gap_map.py:41-46` does not classify, so a rerun raises KeyError at line 68 and the tracked SVG (and fig-alt "the rest green") reflect the old "closed" status. Introduced in `312b953` (inside the Part IX work, before the five reviewed commits). (b) ARTIFACT: `GasLimits` is a `def` (`SlabCoefficient.lean:61`), not audited by design. (c) ARTIFACT: `out/qsign/` at 49-scattering.qmd:255 is relative to `code/sectors/` and exists. (d) `hamiltonian_of_orders` at line 797 is cited with its file at line 782: fine.
- `upstream_stab/out_n24.txt` FAIL (trace side 302.34 vs series 347.32) not yet analysed: passed to the relaunched upstream_stab agent.
- item5 DONE (subagent could not write files; coordinator saved its report as `item5/findings.md`): all claims correct (55 PASS, 0 FAIL, 4 seeded errors detected); exposition nits only. Coordinator verified: `p_i` is the left inverse at l.773 and the particle shift at l.855; "first gap" at l.859 is undefined. Not yet verified: the remaining overloads.
- item3 launched in item5's slot. Subagents may be refused file writes: prompts now ask for the full report in the final message if so.
- item4 DONE (report saved by coordinator as `item4/findings.md`; scripts in `item4/v2/`, 85 PASS, 0 FAIL): correct; 3 low exposition gaps (l.833 omits Nω_j ≥ j/L, coordinator verified; l.834 and l.848 omit ah ≤ 1/2).
- item6 launched in item4's slot. Running: item1, item7b, item3, item6. Still to launch: item2a, item2b, item7a, upstream_recon, upstream_stab.
- item7b DONE (report saved as `item7b/findings.md`): F1 ch. 48 Notes (l.916) silent on prior art of `sec-time-limit` (GKR non-self-adjoint annulus generator, Yao, Trotter 1958, Jakóbczyk–Strocchi) — moderate; F2 E:62 originality includes sine-Gordon (classical range) and lacks "not yet checked independently" — coordinator verified the missing clause; F3 47:356 misattributes sub-threshold SG to Benfatto–Gallavotti–Nicolò — coordinator verified from their title "first few regions of collapse"; F4 optional. Literature quotes from GKR/Trotter/Jakóbczyk–Strocchi not yet rechecked by coordinator.
- item2b launched in item7b's slot. Running: item1, item3, item6, item2b. To launch: item2a, item7a, upstream_recon, upstream_stab.
- item3 DONE (report saved as `item3/findings.md`; 61 PASS, 0 FAIL): correct; wording F1 (l.778 quantifier order ambiguous, coordinator verified), F2 (l.775), F3 (l.782), N1 "refining sequence" undefined (coordinator verified by grep; Lean's `Schedule` is not nested).
- item2a launched. Running: item1, item6, item2b, item2a. To launch: item7a, upstream_recon, upstream_stab.
- item1 DONE (report saved as `item1/findings.md`; 33 PASS, 0 FAIL; Viking job 39535999 COMPLETED exit 0, coordinator verified): Lean matches or exceeds the book; normalization, Krein self-adjointness, background all correct. Flaw: rational L never stated (48:707 "length L>0"; 731 existence only); `probe_schedule_rational` proves Schedule L ⇒ L ∈ ℚ, so both theorems are vacuous at irrational L — coordinator verified text and log. Non-vacuity instance at L = 3/2 elaborates. Label: keep [Theorem] once rationality is explicit.
- item7a launched. Running: item6, item2b, item2a, item7a. To launch: upstream_recon, upstream_stab.
- item2b DONE (report saved as `item2b/findings.md`; 27 PASS, 0 FAIL): correct; F1 rational L (= item1 flaw); F2, F4 minor wording; F3 REJECTED (quoted phrase "increasing spatial width" not in the chapter).
- upstream_recon launched. Running: item6, item2a, item7a, upstream_recon. To launch: upstream_stab.
- item6 DONE (report saved as `item6/findings.md`; all PASS in final outputs; first Riemann run's FAILs were a fixed tolerance on an O(a) error, same data, disclosed): correct; no surviving premise in `full_hamiltonian`; E1 "refines" at l.897 (= item3 N1). Coordinator verified integrability exponent (pair singularity |x|^{-2γ}, γ<1).
- upstream_stab launched (last item), with the old out_n24 FAIL as its first lead. Running: item2a, item7a, upstream_recon, upstream_stab.
- item7a DONE (report saved as `item7a/findings.md`): gap map confirmed (recommend H4/H5 → partly closed, editorial); A1 H5 row lacks β²<2π (verified); A2 new theorems never flagged unchecked; A4 50:125 omits "Krein self-adjoint" (verified); B1 Outlook 51:46 not updated (verified: no diff since fc73246); C1 48:506 uses thm-below-2pi beyond its stated scope (verified wording); several low items.
- item2a DONE (report saved as `item2a/findings.md`): correct; 2 FAILs are quadrature resolution (s2c convergence confirms); ρ overload at 48:603 (verified).
- Running: upstream_recon, upstream_stab. Then: write report.
- upstream_recon DONE (report saved as `upstream_recon/findings.md`; 20 PASS, 0 FAIL): correct; low nits l.550, l.554 (verified). Running: upstream_stab.
- upstream_stab DONE (report saved as `upstream_stab/findings.md`): correct; old out_n24 FAIL = 24-node quadrature (coordinator read diag_A.out: 24 nodes reproduce 302.337…, 240 nodes match the series to 2e-11).
- All reviewers' files copied to `briefs/toda_ix_claude_scripts/<tag>/`. Report written: `briefs/toda_ix_claude_report.md`; indexed in `briefs/README.md`. Nothing committed (await the editor).

## Integration (15 December 2026, Claude Opus 5.5)

- CORRECTION: the coordinator's rejection of item2b F3 was wrong. 48:685 does say "nested in order of increasing spatial width"; the earlier grep needed 60 characters after the match and the phrase ends the line. F3 is verified and integrated.
- Edited: ch. 45, 47, 48, 50, Outlook, App. E, references.bib (trotter1958), code/README.md, lean/toda_lattice/README.md; regenerated part9-foundations/figures/ch45_f33_gap_map.svg (6 PASS).
- Reviewer scripts rerun from briefs/toda_ix_claude_scripts/: all 29 reproduce their recorded PASS/FAIL counts. check-refs passes; HTML scratch render clean. Integration recorded in the report.
- Follow-up: GKR Remark (1) and Jakóbczyk–Strocchi read from editor-supplied PDFs; ch. 48 Notes updated ("closed surfaces" removed, J–S cited, new key jakobczyk1988).
