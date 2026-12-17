# Part IX: printed statements against their Lean theorems

- **Date:** 15 December 2026.
- **Model:** Claude Opus 5.5. Three read-only Claude reviewers (one each for ch. 46, ch. 47 and the window part of ch. 48) compared each statement with the Lean source. The coordinator then reread every headline Lean statement listed below and the definitions that decide a verdict (`uv`, `admissible`, `Krein`, `continuumGreen`, `wick_majorant`). The comparison is not model-diverse.
- **Snapshot:** working tree on `claude/toda-ix-handover-review-bd2a22` after `3136242`. No Lean was built. The audits were rebuilt on Viking at `25c8eb8` (job 39535618; see `toda_ix_claude_report.md`). Every headline theorem below is in an `Audit*.lean` file, and its recorded axioms are only `propext`, `Classical.choice` and `Quot.sound`.
- **Rule for "Complete":** the Lean theorem, read with its definitions, implies the printed statement under hypotheses no stronger than the printed ones.

| Statement | Verdict | Lean theorem(s) | Notes |
|---|---|---|---|
| thm-bounded-weight | Complete | `Toda.Cylinder.existence` (Cylinder.lean:90) | Any real charges; site-dependent fugacities |
| thm-coulomb-gas | Complete | `Toda.Cylinder.coulomb_gas_formula` (TodaLattice.lean:52), `Toda.boltzmann_bounds` (Gas.lean:91) | The headline also gives s ≤ 1 |
| thm-krein-transfer | Partial | `Toda.Cylinder.transfer_vacuum` (TodaTransfer.lean:53), `Toda.Transfer.krein_half` | The operator lives on L²(ν), the Gaussian representation; the unitary map to Lebesgue space is not formalized |
| thm-vacuum-energy | Partial | `Toda.Cylinder.transfer_vacuum` | Same gap. `lattice_vacuum` is conditional, and the book already says so (46:223) |
| prp-continuum-limit | Complete | `Toda.Cluster.finite_volume_existence` (Existence.lean:32) | `uv` is the book's β²_UV and `admissible` is (eq-external-charge-condition) with κ = β²/4π |
| prp-necessity | None | — | |
| thm-below-2pi | Complete | `Toda.NN.Grid.finite_volume` (FiniteVolume.lean:41), `Toda.NN.term_pos`, `Toda.NN.term_bound` (PositiveTerms.lean) | The bound holds on every mesh whose cells contain the insertions |
| lem-newton | Complete | `Toda.Cylinder.newton_bound` (NewtonBound.lean:66) | Coincident sites allowed |
| lem-multiple-sites | Complete, stronger form | `Toda.Cylinder.wick_majorant` (Majorant.lean:41), `Toda.Cylinder.Mode.log_bound` | The lemma is a one-line specialization |
| lem-nn-integral | Complete | `Toda.NN.integral_bound` (Integrability.lean:54) | |
| prp-uv-divergence | Complete | `Toda.Cluster.Shell.uv_divergence` (Divergence.lean:43) | Any meshes with a → 0 |
| prp-sharp-threshold | None | — | |
| thm-nn-distances | Complete | `Toda.NN.nth_neighbour_integral` (NthNeighbour.lean:19) | |
| lem-overlap | Complete | `Toda.Newton.overlap_eq`, `overlap_identity` (Overlap.lean:55, 89) | Any killed network, any regions |
| lem-unit-majorant | Complete | `Toda.Cylinder.Mode.unit_majorant` (UnitMajorant.lean:19) | Radii up to D = 2P+L |
| lem-tightness | Complete | `Toda.Cluster.Geometry.tightness` (Tightness.lean:77) | Any capped pseudometric, K ≥ 2 |
| lem-nested-scales | Complete | `Toda.Scales.Forest.nested_bound` (Nested.lean:73) | Sharper constant, forests |
| thm-cluster-bound | Partial | `Toda.Cluster.cluster_bound` (UniformCluster.lean:67), `Toda.Cluster.parameters` (WideWindow.lean:23) | Only meshes whose cells contain the insertions; constants for each p separately |
| thm-window | Complete | `Toda.Cluster.finite_volume_existence` | Scope paragraph at 48:412 |
| lem-stability | None | — | |
| thm-subsequence-vacuum | Complete | `Toda.Cylinder.Sine.Schedule.hamiltonian_subsequence` (SubsequenceToda.lean:23) | Rational L, now stated in print |
| thm-full-vacuum | Complete | `Toda.Cylinder.Sine.Schedule.full_hamiltonian`, `same_evolution` (FullHamiltonian.lean) | Checked in `toda_ix_claude_report.md` |

Not formalized and given no line: `cnj-correlation-range`, a conjecture. Chapters 49 and 50 cite no Lean.

**What changed in the book.**
- A **Formal proof.** line now follows each statement in ch. 46–48.
- A paragraph in the introduction of ch. 46 explains what "Complete" means, that the statement comparison is not machine checked, and that the lattices refine only at rational aspect ratio.
- The earlier run-in "Formal proof." paragraphs are renamed "Details of the formal proof." (46, 47).
- A paragraph in Appendix C and a note in the README label table.
- Appendix E and the H3 row of ch. 45 now say which Lean proofs are complete.
- No status label was changed. Whether complete Lean proofs should lift the "awaiting independent check" flag on H3 and on thm-below-2pi / thm-window is left to the editor.
