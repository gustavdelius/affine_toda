# item6 · Limit and closure (`thm-full-vacuum`) — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. Snapshot 3c8b285 (`git diff 3c8b285 HEAD -- lean part9-foundations` empty). No Viking job, no local Lean. Earlier `lattice_limit.py`/`.out` leads only.

Taken as given: item 4 (Δ, `capImage` bound for ah ≤ 1/2 incl. h = 0, x = y, `delta_limit`, `wick_open`); item 5 (`interval_sum`); items 1–3 (`hamiltonian_of_orders`, `probe_order`/`positive_of_gas`, `base_bounds` ‖V_{a,0}‖ ≤ 1, `scaledRadius`).

**Verdict: correct.** No mathematical or formal-statement flaw; one minor exposition remark (E1).

| Sub-question | Verdict |
|---|---|
| Domination in `RatioBound.lean`: uniform in mesh, depends on l, zero activities handled | correct |
| Integrability of the dominating function | correct (rests on earlier nearest-neighbour milestone) |
| Null time slices, seam representatives, walls, collisions (`IntervalSites`, `SiteGaps`, `IntervalPoint`) | correct |
| Riemann sum → integral, η_k, k = ⌊t/a⌋+1 | correct |
| No surviving convergence premise in `full_hamiltonian` | correct |
| `Interleave.lean` even/odd, `same_evolution` via `grid_unique` | correct |
| Book 48:880–902 | correct; E1 minor |

## Evidence

Shared module `lattice.py` (from definitions): ω_j = 2 arsinh sin(πj/2M), shifts p = sin(πjx/M)q/√(M sinh ω_j), G, C, Δ mode sums, `copies`, `ends`, `imageLog`, `slabRatio`, `ratioCap`; `locate` with time bins Ioc(−a/2+ha, −a/2+(h+1)a) on rep ∈ (−a/2, 1−a/2] and space bins Ioc(a/2+ja, a/2+(j+1)a) (`Grid.lean`/`Bins.lean`); continuum Green, open covariance, image, source, free terms.

1. `ratio_bound_check.py` → `.out` all PASS: G mode formula = direct inverse at (N,M) = (6,9), (2,3), (1,3) incl. seam (≤ 4e-16); 0 ≤ slabRatio ≤ ratioCap on 3240 configs (d = 2, 3 species, N = 4…128, t ∈ {1/4, 1/3, 0.49}, l = 1..3, forced collisions, all on one site, wall sites, h ∈ {0,k}, h > k); slabRatio = 0 when some h_i > k; max ratio/cap not growing with N (l = 1: 1.11e-11…1.41e-11; loose but uniform); max |Δ| 0.15 vs Σ capImage 10.39.
2. `pointwise_limit.py` → all PASS: cell values f_a(locate x) vs a.e. limit F = 1[all s_i < t]·(1/l!)Σ_species λ e^{−½ΣG_cont q·q}·freeElement·e^{source+difference} for N = 16…4096; generic points l = 1..3 rel. err ~1e-4; near wall (X = 0.013) absent at N = 16 then converges; seam s = 0.9995 at h = 0 with η = 1/2 for N ≤ 256 then h = N−1 > k (value 0); s = t ± 0.003 passes through h = k then settles; small s η = 1/2 then 1; equal times, close pair, one point outside converge.
3. `riemann_integral.py` → `riemann_integral.out` all PASS: a^{2l}Σ_z f_a vs ∫_{((0,t)×(0,L))^l} F, l = 1, 2, d = 2, two species, L = 3/2. t = 1/4, N ≤ 512: error exactly O(a) (order 1.00; error·N → 2.16 (l = 1), 1.45 (l = 2)); Richardson 2v(N)−v(N/2) matches the integral to 2.6e-5 / 3.7e-5. t = 1/3: error·N bounded (oscillates with ka − t ∈ (0,a]).
   Disclosure: the first run (`riemann_integral_first_thresholds.out`) printed FAIL at t = 1/4 with a fixed 5e-3 tolerance at N = 512 (rel. err 6.2e-3, 1.3e-2); data identical; criteria then changed to error·N bounded + Richardson. Coordinator checked both outputs: same errors, criterion change only.

## Derivations

**Domination** (RatioBound.lean:36–62, WickDensity.lean:28–39, IntervalSum.lean:28–39). slabRatio = ∏ copies(k,h_i)/2 · ‖V_{a,0}‖^k e^{⟨u,D_k v⟩} · e^{ends+imageLog}. If all h_i ≤ k and ka ≤ 1/2 then |h_i−h_j|a ≤ 1/2 and: copies/2 ∈ [0,1] (RowCount.lean:20); ‖V_{a,0}‖ ≤ 1; ⟨u,D_k v⟩ ≤ Σ|u_j||v_j| (r_j < 1); |⟨u,D_{k−h}p⟩| ≤ Σ|q_c||u_{j,c}| = `endCap` (|p_{j,c}| ≤ |q_c|/√(j+1), ShiftLimit.lean:9); |imageLog| ≤ ½Σ S|q_i·q_j| (item 4). u, v on fixed `Index W R` (original cutoff), so ratioCap depends only on (L, u, v, q_1…q_l): uniform in mesh, e^{O(l²)}. If some h_i > k, `copies_out` gives 0. `interval_domination` bounds each species term multiplicatively by (∏activity·weightAt)·B, B = `densityCap`, never dividing by a weight; zero activity makes both sides vanish; weightAt = exp(…) ≠ 0.

**Integrability.** `dominated_slab` (SlabDominated.lean:13–53): quadrature function ≤ B·C·∏_i d_i^{−γ} on (circumference 1 × (0,L))^l, d_i = min(min(1,L)/4, distance from x_i to nearest other point), γ = max‖q‖²/4π < 1; via `small_exponent`, `step_bound`, `integral_bound` (earlier milestone, not rechecked formally). Check: d_i^{−γ} ≤ r^{−γ} + Σ_{j≠i}|x_i−x_j|^{−γ}; expansion gives functional graphs; a 2-cycle gives |x_i−x_j|^{−2γ}, locally integrable in 2D iff γ < 1 (coordinator verified); tree edges integrable one variable at a time. Equivalently n points clustering need nγ < 2(n−1), worst n = 2. Toda: ‖βα‖² ≤ 2β² < 4π (FullHamiltonian.lean:28–31). Uncovered wall strips contribute 0; `quadrature_integral` gives exactly a^{2l}Σf.

**Null sets and cells.** clockTime ∈ (0,1]; `ae_clock` removes clockTime = 1 (time 0) and = t; `ae_interior`, `ae_distinct` remove walls and coincidences. For a < 1−s, rep = s (IntervalSites.lean:51–54; book's s ≤ 1−a/2 weaker, suffices), so |ah − s| ≤ a/2. `inside`: 0 < h < k eventually, η = 1 (`copies_in`); `outside`: s > t ⇒ h > k eventually ⇒ f = 0. `gap_small`: s_i, s_j < t < 1/2 ⇒ |h_i−h_j|a ≤ 1/2 eventually (needed by `delta_limit`). Injectivity ⇒ off-diagonal Green limit (PeriodicValue.lean:23–42). Lattice collisions of distinct continuum points occur on finitely many meshes and are covered by the uniform bound (`ratio_bound` no distinctness; `imageLog_bound` includes diagonal). On excluded slices the limit differs (half value at s = 0; oscillating η at s = t) but they are null (confirmed numerically).

**Riemann sum.** k = `sample` = ⌊t(T+1)⌋+1 = ⌊t/a⌋+1 (TimeSamples.lean:23, GridEvolution.lean:17); `ticks_fit`: ka ≤ 1/2 ⇒ k ≤ T = N−1; weights 1/2, 1, …, 1, 1/2 are trapezoid weights; rate O(a) set by ka − t.

**Premises.** `full_hamiltonian` hypotheses: b : Schedule L, α, β, z, w, hz z > 0, hw w_j > 0, hα ‖α_j‖² ≤ 2, hu β² < 2π. It applies `hamiltonian_of_orders` whose only extra premise `ho : PositiveOrders` is `all_positive` (hq inline): `positive_of_gas` ← GasLimits from `gas_of_densities` ← hq + SlabDensities from `all_densities` (no hypotheses) = `densities_of_intervals` (IntervalLimits) applied to `intervals` (no hypotheses). `intervals` uses `inside_limit`, `outside_limit` with hypotheses from the a.e. sets; `values_sum`, `values_bound` eventually via `wide`, `interval_short`. `densities_of_intervals` uses t = dt n < 1/2 (n ≥ 2). `AuditInterval.lean:60–107` lists `#print axioms` for the chain (output covered by coordinator's Viking job 39535618).

**Interleave** (Interleave.lean:50–106): t(2i) = b.t i, t(2i+1) = c.t i (same for w); valid Schedule since t → ∞. `step_eq`: step depends only on (t, w, g) (`onMesh` uses canonical `inj w R`). `grid_compare` composes the interleaved GridLimit with i ↦ 2i, 2i+1; uniqueness of limits gives U t = Z t = V t for t ≥ 0. `grid_of_densities` needs only hq, so `same_evolution` holds for any `GasData J R 0` with ‖q‖² < 4π (more general than the book).

## Book 48:880–902

Every sentence true and matches Lean: k = ⌊t/a⌋+1 and k < N; A_a ≤ e^{‖u‖‖v‖} (Lean sharper); mesh-independent shift bounds; ah_ij ≤ 1/2 unless summand vanishes; 0 ≤ f ≤ Bρ; null slices at 0 and t; |ah_i − s_i| ≤ a/2; the two cases; free element, E_i, image and Green limits; dominated convergence; interleaving. Conclusions match Lean (PositiveTimes + GridLimit, energy limit, `same_evolution` for t ≥ 0).

**E1 (exposition, minor)**, l.897 (and 707): "refining sequence" means only N_i → ∞; the interleaved sequence is not monotone. Replace "The interleaved sequence still refines." by "The interleaved sequence still has $N_i\to\infty$, so it is again a refining sequence in the sense above." (Overlaps item3 N1: "refining sequence" is never defined.)

**Label:** supports keeping [Theorem] on `thm-full-vacuum`, conditional on items 1–5 and the build/axiom check.

## Not checked

Lean build and `#print axioms` output (coordinator's build); formal content of `nearest_neighbour_integral`, `step_bound`, `green_limit`/`square_off_diagonal`, `norm_limit`, `transport_limit`, `endValue_limit` (tested only via evidence 2–3); `base_bounds`, scaledRadius = ρ(V_a) (item 1). Scripts model ‖V_{a,0}‖ as F_a^{1/N} (common factor; does not affect tests).
