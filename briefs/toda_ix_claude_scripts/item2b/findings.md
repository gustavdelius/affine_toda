# item2b · Embeddings, free continuity and compactness, selection, `thm-subsequence-vacuum` — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. HEAD 25c8eb8, snapshot 3c8b285; the Lean files below are unchanged between 6b68818 and 3c8b285, book l.683–731 unchanged since 6b68818. No Viking job.

Book: 48-continuum-window.qmd l.683–733. Lean read in full: CommonRows, CommonSign, NestedModes, PadModes, RowPowers, OccupationEnergy, StrongModes, FreeContinuity, ModeCutoff, FreeSmoothing, TimeSamples, TimeClusters, TimeLimit, TightToda, ModeReconstruction, SubsequenceToda. Interfaces: RefiningRows, LiftZero, PositiveTimes, WeakVacuum, WickCompact. Taken as given: abstract criteria l.533–681 (`toda_reconstruction`, `wick_collective`/`compact_end`, `collective_norm`, `stable_steps`, `short_limit`, `relative_vacuum`).

**Verdict: correct** in book and Lean; one moderate exposition flaw (F1, rational L). Keep [Theorem] after the fix, subject to the check of l.533–681.

## Scripts (coordinator recounted: 27 PASS, 0 FAIL)

- `check_multipliers.py`: one-mode spectrum of K is ρrⁿ; Gram e^{uv}, KC(u) = ρC(ru); j/L ≤ ω_j/a ≤ jπ/L; e^{-C} ≤ F_a ≤ 1; multiplier bounds at l.691.
- `check_selection.py`: ⌊s/a⌋a ≥ s/2 once a ≤ s; {E ≤ B} finite; tail bound M e^{-sB/(2L)}; free powers strongly convergent at zero on a fixed slice; A^k = eV^kp (k ≥ 1), A^0 = 1 ≠ ep, A^k = A^l A^{k−l}; explicit meshes valid; Krein identity ⟨(B−D)x,y⟩ = ⟨x,S(B−D)Sy⟩; rank-one counterexample B_i = |e₁⟩⟨e_i| (collective compactness + strong convergence ⇏ norm convergence: why the parity argument is needed).
- `check_free_limit.py`: norm convergence of free powers at t = e/2 incl. coordinates outside the slice (L = 3/2: sup_n |m_i − e^{tB_L−tπE/L}| 6.6e-3 → 3.2e-5); no norm convergence as t → 0 (sup |m_i − 1| = 1), justifying "strongly at zero"; varying vectors x_i = x + e_{n*}/(i+1), k_i a_i → 0 incl. k_i = 0: error 0.39 → 0.021 (~√(ka)); parity φ_n(−x) = (−1)ⁿφ_n(x), truncated common space with pe = 1, ⟨ex,Sy⟩ = ⟨x,Ppy⟩, S involutive symmetric, nested slices; toy selection (full sequence spread 4e-4 to 0.26) where the display at l.722–725 holds at every n with k−l ∈ {0,1,2,3,7} and Z(p_n,d_n) → U(t)x at t = √2; square meshes exist for every tested p/q, none for L = √2.

## Verdicts

| # | Claim (book line; Lean) | Verdict |
|---|---|---|
| 1 | Slice images form a common space, closure `H R`, nested slices (685–687; `CommonRows.lean:10–15`, `NestedModes.level_mono`, `vector_widen`) | correct |
| 2 | Parity S self-adjoint involution preserving H, compatible with lattice flip (687; `CommonSign.involution`, `symmetric`, `compatible`, `reverse_stable`) | correct |
| 3 | A^k = eV^kp (k ≥ 1), A^0 = 1 (664; `LiftZero.lifted_power`) | correct |
| 4 | Multiplier bounds, C = d·q*/(1−q*)² (689–694; `OccupationEnergy.damping`, `FreeHeat.cost`) | correct |
| 5 | Free continuity at zero incl. varying vectors (696; `FreeContinuity.zero_fixed`, `free_zero`, `StrongModes`) | correct |
| 6 | Free compactness (698; `FreeSmoothing.output_compact`, `free_compact`, `ModeCutoff`) | correct |
| 7 | Diagonal selection, cluster-point identification incl. k−l = 0 and order of limits (715–726; `TimeSamples`, `TimeClusters.select`/`identify`, `TimeLimit`) | correct |
| 8 | Upgrade to operator norm; U(t) compact for t > 0 (728; `compact_limit`, `positive_times`) | correct, given criterion l.641–681 |
| 9 | `thm-subsequence-vacuum` vs `hamiltonian_subsequence` | conclusions match; hypothesis on L misstated (F1) |
| 10 | Square meshes at every positive rational L (731; `Schedule.rational`) | correct; and only for rational L |

## Key derivations

1. Common space: `levels R` = sup over W of nested `level W R` = union; `common` its closure. `vector_widen`: C_W(u) and C_V(fill u) have the same image, so the preimage of level V is a closed subspace containing a total set. `Model` chosen by `Classical.choice` is harmless (`on_vector` fixes the isometry on a total set). `outside`, `diagonal`, `parity` are theorems, not hidden fields.
5. Continuity at zero: for coordinate n in slice W with W ≤ m.W, exp(−ka(C+πE/L)) ≤ multiplier ≤ 1 → 1 as ka → 0; |t−1||x_n| ≤ |x_n| dominates; `dense_contractions` passes to varying vectors.
6. Compactness: `outputs` ranges over every `Mesh 1 L` with ka ≥ s/2; `compact_tail` truncates to the finite set of `finite_low B`, multiplier ≤ ε off it.
7. Selection: l_i(p) = `sample` = ⌊pN_i⌋+1 ≥ 1; diagonal selection via Tychonoff over countable ℚ₊×ℕ² (equivalent to book's diagonal argument); in `identify`, r = k − l in ℕ but `hle` gives l ≤ k. k−l = 0: A^0 = 1, term is ‖x − d_n‖, no special case. Display l.722–725 has a single limit n → ∞ along i = i(n), no interchange: e^{C'la_i} ≤ e^{C'(p_n+1/n)} bounded; ‖A^{k−l}x − d_n‖ ≤ ‖A^{k−l}x − x‖ + ‖x − d_n‖ → 0 by FreeZero ((k−l)a → 0); A^{k_{i(n)}}x → y along the subsequence. Z(p_n,d_n) independent of y, k ⇒ all cluster points coincide; relative compactness ⇒ convergence. Lean quantifies over every f → ∞ (matches l.673).
9. Statement vs `SubsequenceToda.lean:23–37`: `StrictMono f`; `PositiveTimes`; `GridLimit.strong` (stronger than book wording); U(t) compact for t > 0; `Evolution`; `Reflects`, dense domain, closed generator, graph = `dualPair` (Krein self-adjoint); unit eigenvector at E₀, −(t+1)·log scaledRadius → E₀, E₀ ≤ Re E. Hypotheses β² < 2π, ‖α_j‖² ≤ 2, z > 0, w_j > 0 match; Lean allows empty charge/component sets (harmless). Subsequence depends on gas data: Lean docstring says so, book does not.
10. Schedules: (w+2)/(t+1) = L with w, t ∈ ℕ forces L ∈ ℚ₊. `rational p q`: t = q(i+2)−1, w = p(i+2)−2, N_x = p(i+2) ≥ 2, t ≥ i (as at l.731). `rational` is a `def` (no `#print axioms` entry); no sorry/admit/axiom by grep.

## Flaws

- **F1 (exposition, moderate)**: 48:707 "spatial interval at length $L>0$"; hypothesis forces L = N_{x,i}/N_i rational; vacuous for irrational L; rationality first at l.731. Inherited by `thm-full-vacuum` (l.885) and E:62. (Same as item1 Flaw 1; coordinator verified.) Replacements: l.707 "…at a rational length $L>0$; square meshes with $N_ia_i=1$ and $N_{x,i}a_i=L$ exist only for rational $L$."; l.731 "Square meshes of the stated kind exist exactly when $L=p/q>0$ is rational."; E:62 "at fixed rational spatial length".
- **F2 (exposition, minor)**: l.707 does not say which powers converge on which space. Replace "the embedded interacting powers" by "the embedded powers $A_i^k=e_iV_{a_i}^kp_i$ ($A_i^0=1$) on the occupation space $\mathcal H$ constructed above"; add "The subsequence may depend on the charges and activities."
- **F3 — REJECTED by coordinator; rejection withdrawn at integration (the phrase ends l. 685, which the coordinator's grep missed), F3 verified and integrated**: claimed l.685 says "nested in order of increasing spatial width"; that phrase does not occur in l.683–690 or elsewhere in the chapter (grep).
- **F4 (exposition, minor)**: C = constant (l.689) and coherent vector C(u) (l.605–620); D = countable dense set (l.715), D = U(1) (l.648), D(z) (l.523), D_a (l.576). Suggest $C_L$ and $\mathcal D$. (Not yet verified line by line by coordinator.)

No proof or Lean flaw for this item.

## Not checked

l.533–681 and their Lean (StableSteps, ShortTime, CompactEnd, Collective, WickHamiltonian, GridWick, relative_vacuum); Fock isometry and coherent totality (FockRow.model_exists, GramIsometry, CoherentRow.total, PacketTotal) beyond one mode numerically; FreeHeat trace bounds (free_ceiling, trace_bound); files of 0f070d9 (FullModes, ExactHeat, FreeEvolution); scaledRadius = ρ(V_a) and normalization (item 1); Lean build and axiom audit.
