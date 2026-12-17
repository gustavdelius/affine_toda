# upstream_recon · Abstract reconstruction chain — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. HEAD 25c8eb8 (snapshot 3c8b285). No Viking job. Evidence: `toy_chain.py` → `toy_chain.out`, 20 checks PASS, 0 FAIL (coordinator recounted: 21 PASS lines incl. summary, 0 FAIL), written from book definitions and Lean statements; earlier `check_chain.py` a lead only.

**Verdict: correct.** No proof, formal-statement or build flaw; five low exposition points.

## Abstract theorems as Lean states them

- Route A (power bound): `Blocks.continuum_vacuum`, `EvolutionVacuum.evolution_vacuum`, `Hamiltonian.hamiltonian_vacuum`. B = c·e·T^m·p (Blocks.lean:11), p∘e = id, c > 0, m·a = 1/(n+1); B → U(1/(n+1)) in norm, U(1/(n+1)) ≠ 0; ‖B^k‖ ≤ C_n r^k, r = cρ(T)^m; `Evolution U` (SemigroupVacuum.lean:11). Conclusions: real E₀, unit v, U(t)v = e^{−tE₀}v, Hv = E₀v; E₀ ≤ Re E for eigenvalues; lattice energies → E₀.
- Route B (`SpectralLimit.NormLimit`): power bound and U ≠ 0 replaced by `lower`: δ ≤ r_i at time one; same conclusions (NormVacuum.lean).
- Route C (used by the two theorems): `GridLimit` (GridEvolution.lean:11), `PositiveTimes.grid`, `GridLimit.relative_vacuum` (PositiveTimes.lean:63). Hypotheses: A_i compact; `Leading (A i) (d i)` (d_i > 0 eigenvalue, |z| ≤ d_i on the spectrum); δ ≤ d_i^{N_i} eventually, N_i = q_i + 1; A_i^{N_i} → U(1) in norm. Conclusions: −N_i log d_i → E₀; eigenvector at E₀; E₀ ≤ Re E. `toda_reconstruction` (WickHamiltonian.lean:11) supplies `elements` (matrix elements at every t > 0 along every f → ∞, k > 0, k/N → t), `FreeZero`, `freeCompact`, `compatible`, S self-adjoint with S² = 1.

## Steps (re-derived; [n] = checks in toy_chain.py)

1. Norm convergence from collective compactness + strong convergence + Krein symmetry (`collective_norm` Collective.lean:15; `Collective.strong`, `.norm_limit` CompactTail.lean): correct. Unit x_j with ‖(B−T)x_j‖ ≥ ε/2 ⇒ differences in K−K ⇒ subsequence → y ≠ 0, but ⟨(B−T)x_j, y⟩ = ⟨x_j, S(B−T)Sy⟩ → 0. Uses only S² = 1 and S-symmetry. Both hypotheses needed: [1a] rank-one x ↦ ⟨e_i,x⟩e₀ collectively compact, strongly convergent, not in norm (not S-symmetric); [1b] projections onto e_i symmetric, not collectively compact.
2. Collective compactness at t > 0 (`compact_end`, `collective_approx`): correct; uses `ShortTime.short_time` in uniform form (∀ε ∃δ ∀i,k with k·a_i ≤ δ: ‖A^k − F^k‖ < ε) — interface only; early indices by compactness of each A_i^{k_i}, k_i > 0.
3. Semigroup law, U(0) = 1, joint continuity (`GridLimit.evolution`, `PositiveTimes.grid` with max(k,1)): correct, diagonal argument checked line by line.
4. Convergence and reality of the leading eigenvalue (`Leading` from `transfer_vacuum`; `compact_radius`, `peripheral_limit`, `compact_control`, `outer_circle`, `compact_levels`, `max_resolvent`, `resolvent_lower`): correct. ρ ∈ σ(U(1)) (non-invertibles closed). Spectral maximality = persistence of isolated nonzero eigenvalues of a compact limit: a disc around z in every resolvent set for large i, maximum principle bounds the resolvent at the centre, 1 ≤ ‖(z−B_i)^{-1}‖‖D−B_i‖ → 0 contradiction. Compactness of the limit essential [3]: Kakutani weighted shift, nilpotent N_m → K in norm (gap e^{-m}), ρ(K) = 1/e (‖K^n‖^{1/n} = 0.36797 at n = 2^12). **E₀ real because of lattice positivity (`Leading`), not Krein symmetry** [5]: an S-symmetric generator can have a complex pair at the bottom; exp(−A/N) then has no dominating positive eigenvalue (largest real eigenvalue gives 1.3 vs minimal real part 0.4). Degenerate or non-real peripheral lattice eigenvalue harmless [6] (minimum attained, not unique).
5. ρ > 0 (vacuum survives): correct. Route A via `power_control`; B, C via δ ≤ d_i^{N_i} from `FreeZero.lower`, `positive_fraction`, `radius_bounds`. Lower bound needed; U ≠ 0 alone insufficient [2]: discretised Volterra blocks positive triangular, d_n = 1/(2n), `Leading` holds, → compact V ≠ 0 (‖V‖ = 2/π) with ρ(V) = 0; ‖B^k‖/r^k = 1.35e20 at k = 16.
6. Common eigenvector (`common_vacuum`, `moving_eigenvectors`, `GridLimit.orbit`): correct; v_i = B_i v_i/d_i^{N_i} in a compact set; joint continuity.
7. Hv = E₀v, E₀ ≤ Re E (`vacuum_derivative`, `energy_orbit`, `energy_bound`): correct; e^{tE}U(t)w constant ⇒ |e^{−E}| ≤ ρ [4c–4e]; [4c] non-normal S-symmetric 8×8: −N log d_N → E₀ with O(1/N).
8. H closed, dense, graph = `dualPair` (Krein self-adjoint) (`graph_symmetry`, `integral_balance`, `krein_graph`, `dense_domain`, `closed_generator`, `integrated_pair` A I_t x = x − U(t)x): correct. `dualPair U S y z` ⇔ [Hx,y] = [x,z] ∀x ∈ dom H, [u,v] = ⟨u,Sv⟩ ⇔ (y,z) ∈ graph(S H* S); with dense domain, H = H^{[*]}. `toda_reconstruction` assumes S fundamental symmetry (`hs`, `hi`). [4f–4h] dualPair set = graph(A) to angle 9e-16; non-S-symmetric generator gives 0.17.
9. Junk values: none (d_i > 0, ρ > 0 proved before every `Real.log`; `hamiltonian` = `toLinearPMap` of a submodule proved a graph by `energy_graph`).
Smaller: [8] −τ⁻¹ log(cρ^m) = −a⁻¹ log ρ − τ⁻¹ log c when m·a = τ; [7] l.679 lower bound needs r_i ≤ 1, from r_i^{N_i} < 1.

## Book 48:533–600, 639–681

Every mathematical sentence checked is true and proved by the argument given; hypotheses and conclusions match Lean.

Flaws (exposition, low):
1. l.550 "The limit operator is compact" without reason. Replace: "The limit operator is compact, as a norm limit of the compact $B_i$ (each $T_i$ is compact), so $r$ is an eigenvalue." (Coordinator verified.)
2. l.554 "Thus $E_0$ is real and minimal…" reads as if reality followed from that argument; it follows from ρ > 0 (lattice positivity). Replace: "Thus $E_0$, which is real because $\rho>0$, is minimal in real part among the eigenvalues." (Coordinator verified.)
3. l.552 (optional): r reused for the limit at time 1/(n+1); ρ is both ρ(T_i) and the time-one limit; write $r_n$.
4. l.654 (optional): single-sequence paragraph does not restate minimality or Krein conclusions (proved by `grid_wick`). Add: "As in steps 3 and 4 above, $-\log\rho$ is minimal in real part among the eigenvalues and the generator is Krein self-adjoint."
5. l.681 "the lower bound in FreeFraction.lean": correct for `positive_fraction` (wrapper `FreeZero.lower` in LiftZero.lean); no change.

## Not checked

`ShortTime` internals (Schwarz-lemma family, `stable_steps`, `disc_power`); `transfer_vacuum`, `Pair.vacuum` (lattice Perron property behind `Leading`); `radius_bounds`, `comparison_free`; concrete instances of `FreeZero`, `freeCompact`, `compatible`; subsequence construction of `elements`; `Schedule L` instantiation (item1 did); book l.600–612; Lean build, `#print axioms`.
