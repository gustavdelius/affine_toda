# item1 · Statement and normalization — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. Lean and book identical to 3c8b285 (HEAD 25c8eb8).

Evidence in this directory:
- `normalization.py` / `.out`: 33 PASS, 0 FAIL (coordinator recounted). A first lower-resolution run failed two trace checks at 7e-6, 3e-5 relative error; raising Gauss–Hermite order gave 2e-8, 3e-7 (quadrature error).
- `ProbeItem1.lean`, `viking_39535999.log`: Viking job 39535999 COMPLETED, exit code 0 (coordinator verified). Job 39535989 failed only in the referee's own helper (`rw` motive error).
- `imports.py`. Earlier `free_transfer.py` unused.

## Verdict table

| Question | Verdict |
|---|---|
| Lean `full_hamiltonian` / `same_evolution` vs `thm-subsequence-vacuum` / `thm-full-vacuum`, conjunct by conjunct | correct: Lean matches or exceeds the book |
| Normalization: scalar (e^{B_a}/Tr K^N)^{1/N}, energy −N log scaledRadius = −N log ρ(V_a), same reference for every power | correct |
| Graph equality ⇒ Krein self-adjointness with adjoint domain dom H; densely defined; closed | correct |
| `background`: charges βα_j, activities z·w_j, Wick factor exp(G_cyl(u,u)‖q‖²/2) | correct |
| Hypotheses satisfiable; schedules exist for every positive rational L | correct |
| Book statement on the range of L | exposition flaw (rationality implicit) |

## Lean statement unfolded

- `Schedule L` (FreeContinuity.lean:11): t → ∞, 0 < L, (w+2)/(t+1) = L. "Refining" = N_i → ∞ only, no nesting.
- `PositiveTimes` (PositiveTimes.lean:9): operator-norm convergence along every f → ∞. `GridLimit` (GridEvolution.lean:11): strong convergence incl. t = 0, varying vectors. `Evolution` (SemigroupVacuum.lean:11): semigroup, joint continuity, t ≥ 0.
- `hamiltonian` (Hamiltonian.lean:11–24): minus the right derivative at 0 of U(t)x; standard generator, U = e^{−tH}.
- `dualPair` (DualGraph.lean:17): ⟪w,Sy⟫ = ⟪x,Sz⟫ for all (x,w) in the graph; with [u,v] = ⟪u,Sv⟫ this is [Hx,y] = [x,z], the Krein adjoint relation. Graph equality ⇒ H = H^[*] = S H* S, domain dom H.
- S real-sign self-adjoint involution (CommonSign.lean:90–109). Closed = Mathlib `LinearPMap.IsClosed`; dense = `domain.topologicalClosure = ⊤`. Eigenvalue conjuncts: "unit eigenvector", "E₀ ≤ Re E among eigenvalues".
- Axioms of `full_hamiltonian`, `same_evolution`, `Schedule.rational`: propext, Classical.choice, Quot.sound only (job 39535999).
- Junk values: log(scaledRadius) has positive argument by `radius_bounds`; `tr` (DiagonalTrace.lean:31, `Classical.choose` basis) internal only, no downstream conclusion mentions traces; U at t < 0 never read.
- `hα`, `hu` enter only through ‖βα_j‖² < 4π (WickHamiltonian.lean:28–31). `same_evolution` assumes just that, with activities ≥ 0.

## Normalization: independent computation

One field component, up to N = 3 time slices and 2 interior sites, generic charges (T not self-adjoint):
- G_cyl(u,u) time-independent; cylinder activity sum = N × row mass.
- e^{B}·Tr T^N / Tr K^N = Ξ_a, Ξ_a computed as the `latticeXi` series and as a Gaussian expectation; e.g. (N,W) = (3,0): 1.5546997446 three ways.
- freeShare ≤ scaledRadius^N ≤ ‖V_a‖^N ≤ Ξ^±; e.g. (2,1): 0.817 ≤ 3.835 ≤ 4.215 ≤ 4.620.
- ρ(V_a^k) = scaledRadius^k for k ≠ N.
- β = 0 satisfies all hypotheses and is exactly solvable: E = −(W+1)a z Σw − Σ log(1 − r_j^N); energies along `Schedule.rational` converge to E₀ = −L z Σw − Σ_j log(1 − e^{−jπ/L}) for L = 3/2, 2/3, 7/5.

## Vacuity and satisfiability

- `Schedule L` exists iff L is a positive rational. If: `Schedule.rational` (SubsequenceToda.lean:51–66; no ℕ-subtraction truncation). Only if: `probe_schedule_rational` (ProbeItem1.lean:7), proved on Viking.
- Hence **both theorems are vacuously true for irrational L.**
- `probe_instance` applies `full_hamiltonian` to `rational 3 2`, J = R = Unit, α = 0, β = z = w = 1, and elaborates.

## TodaTransfer vs CyclicTrace (both load-bearing)

- `transfer_vacuum` (TodaTransfer.lean:53): lattice Krein structure, compactness, leading eigenvalue; used by `Blocks.spectral_data`, `BlockRadius`, `KreinLimit`, `FreeOrder.comparison_free`, `NormGas.trace_control`.
- `trace_factor` / `cyclic_trace` (CyclicTrace.lean:11, 31): Tr T^N/Tr K^N = Ξ; feed `freeTrace_spec` → `thermal_eq` → `scaled_trace` → `norm_gas` → `normalized_norm` / `time_bound` (stability bound) and the upper half of `radius_bounds`.
- The book attributes them correctly.

## Flaws

1. **Exposition (book), minor–moderate.** `thm-subsequence-vacuum` (48-continuum-window.qmd:707) says "length $L>0$" and "every refining sequence of square meshes"; at unit circumference such meshes exist only for rational L. Rationality appears only after the proof (l.731) as existence for rational L; irrational L is never said to be excluded (coordinator verified l.707, l.731). Same omission: `thm-full-vacuum` (by reference), E-original-results.qmd:62, 45-twelve-gaps.qmd:65, 48:438, 50-unitarity.qmd:89, 109, 125, 133. No text claims an existence construction at irrational L.
   Proposed:
   - l.707 first sentence: "Fix the Wick reference circumference at one and the spatial interval at a rational length $L>0$. Square meshes of spacing $a=1/N$ fit this cylinder only when $L=N_x/N$ is rational."
   - l.731: "Square meshes of the stated kind exist exactly when $L=p/q>0$ is rational."
   - E:62: "at fixed rational spatial length".
   - 45:65, 48:438: add "and rational spatial length" after "unit Wick reference circumference".
   - Optional remark (inferred, NOT checked in Lean): a²z and the lattice Green function are invariant under (P, L, a, z) → (1, L/P, a/P, zP²), so the result covers any circumference with rational aspect ratio L/P.
2. **Formal statement: none found.** Lean is more general in three harmless ways (refinement = N_i → ∞ only; strong convergence with varying vectors; `same_evolution` for any gas with nonnegative activities and charges below 4π). Equality of E₀ across sequences is not stated in Lean but follows in one line from `same_evolution`.
3. **Cosmetic.** "Minimal among eigenvalues" is accurate; for an eventually compact semigroup it equals min Re σ(H), which Lean does not prove.

**Label recommendation (item 1 scope):** keep [Theorem] on both, once rationality of L is explicit.

## Not checked

Soundness of the inferences inside the chain (items 2–6; relied only on the Lean build); d > 1 and larger lattices; basis independence of `tr`; full-library build and audit lists; literature and originality.
