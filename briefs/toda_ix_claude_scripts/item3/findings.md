# item3 · Uniqueness test — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. HEAD 25c8eb8, scope identical to 3c8b285. No Viking job. Earlier partial files (`coherent_slab.py`, `taylor_bruteforce.py`) not relied on.

Scope: book 48-continuum-window.qmd l.769–799. Lean read in full: DiscOrders, ActivityTests, TestSelection, CoherentTests, OrderCriterion, OrderZero, OrderHamiltonian, SlabCoefficient, ChargeShift, SlabWeights, SlabMatrix, HalfInsertion, SlabDeriv, SlabOrders, DiscStep, DiscRescale, TimeSamples, GridEvolution, LiftZero, SlabCriterion; connections only: DensityLimit, FullHamiltonian; SlabLimit.md.

**Verdict: correct.** No mathematical or formal error; minor wording F1–F3, undefined term N1.

## Scripts (coordinator recounted: 61 PASS, 0 FAIL)

- `s1_jet_algebra.py`: generic finite model mirroring `slab`, `blank`, `addAt`, derivative recursion (`markSum`/`jet`). A `blank_step`; B n-th derivative at 0 = ordered sum (n ≤ 3, k = 1..3); C Σ b_n = f(1/2) = e^{X/2}Ke^{X/2}; D |b_n| ≤ M 2^{-n}; E each time slice has 2η_k(h) half rows, regrouping reproduces ordered sum at n = 1, 2.
- `s2_gauss_slab.py`: actual Gaussian row, M = 3 (two sites, two sine modes), by quadrature: sine basis, Kh = ρh, ⟨C(u),C(v)⟩ = e^{u·v}, KC(v) = ρC(rv), ‖K‖ = ρ; charge shift; `slab_matrix` vs own `response`/`pairsLog` (10 random slabs incl. zero gaps, rel. err 9e-16); domination ‖e^{zX}Ke^{zX}‖ ≤ ‖e^{Y}Ke^{Y}‖ for |z| ≤ 1 (max ratio exactly 1 at z = 1, equality expected); FFT Taylor coefficients = ordered sum / 2^l l! (k = 1, 2; l = 0..3; ≤ 1.5e-15), all summands positive; Cauchy constant M = ‖C(u)‖‖C(v)‖‖D_bal‖^k (worst ratio 0.235).
- `s3_sample_times.py` (exact rationals): t < ka ≤ t + a; for t = 1/(n+1), n ≥ 2, eventually ka ≤ 1/2 and k < N; at n = 1, ka > 1/2 always (so n ≥ 2 needed; covered by "all large n"); ⌊t(n+1)⌋/(n+1) ↑ t; meshes N = q(i+2), M = p(i+2) give Ma = L exactly.

## Verdict table

| # | Claim | Verdict | Evidence |
|---|---|---|---|
| 3a | Why ζ = 1/2 | correct | §1; `disc_rescale` (DiscRescale.lean:33), `blank_step` (SlabDeriv.lean:56); s1 C |
| 3b | b_{i,l} = f^{(l)}(0)/(2^l l!), Σ_l b_{i,l} = f_i(1/2) | correct | `halfTerm` (DiscOrders.lean:10), `half_series`; s1 C, s2 |
| 3c | Cauchy bound \|b_{i,l}\| ≤ M2^{-l}, M = ‖C(u)‖‖C(v)‖e^{C₂(t+1)} | correct | §2; `half_bound`, `probe_bound` (ActivityTests.lean:31); s1 D, s2 |
| 3d | Tannery: summable dominating sequence, uniform in mesh | correct | `half_limit` uses `tendsto_tsum_of_dominated_convergence` |
| 3e | Coefficient = ordered half-row sum / (2^l l!) | correct | §3; s1 B, s2 |
| 3f | End rows carry half the activity (2η_k) | correct | s1 E |
| 3g | Charge shift, propagation, slab matrix element, positivity | correct | s2 |
| 3h | Quantifier order (PositiveOrders, GasLimits, OrderLimits, Determined) | correct in Lean; book sentence ambiguous (F1) | §4 |
| 3i | Totality + semigroup law give equality for all t ≥ 0; sub-subsequences give full sequence | correct | §5; `tests_ext`, `reciprocal_ext`, `Determined.unique`/`.full`; s3 |
| 3j | `sample` = ⌊t/a⌋+1; same per-step scalar for every elapsed time | correct | TimeSamples.lean:23, `ticks`, `freeScale` (DiscStep.lean:19); s3 |
| 3k | `hamiltonian_of_orders` needs only PositiveOrders + gas-data hypotheses | correct | §6 |
| 3l | Book l.769–799 sentence by sentence | correct, wording F1–F3 | §7 |

## Derivations

§1 ζ = 1/2. Book D(z) = e^{zRX/2}V_{a,0}e^{zRX/2}, D(1/R) = V_a; R = 2 gives D(ζ) = e^{ζX}V_{a,0}e^{ζX}, physical point ζ = 1/2. Lean `probe` uses `discStep m (enlarge g 2) z` with half potential X (`X_value`); `disc_rescale` identifies value at 1/2 with `normalizedStep`. |ζ| ≤ 1 ↔ activities up to twice physical; split-gas stability holds for any activities (only ‖q‖² < 4π matters, `split_small G hq`). Any R > 1 works; R = 2 gives 2^{-l}. 1/l! is Taylor.

§2 Cauchy/Tannery. ‖e_i‖, ‖p_i‖ ≤ 1 ⇒ |f_i(ζ)| ≤ ‖C(u)‖‖C(v)‖‖D_bal‖^k ≤ ‖C(u)‖‖C(v)‖e^{Cka}; C from `stable_steps` for `balancedGas (enlarge g 2)`, all i; `disc_power` uses one-step bound + submultiplicativity. ka ≤ t + a ⇒ M = ‖C(u)‖‖C(v)‖e^{C(t+1)}, independent of i, l (Lean says "eventually"; holds for all i). Σ M2^{-l} = 2M; Tannery needs only convergence of each b_{i,l}: l = 0 from `order_zero`, l ≥ 1 hypothesis. Short times not needed here (`probe_limit` for every t > 0); the restriction t = 1/(n+1), n ≥ 2 comes from the density argument (k < N, ka ≤ 1/2) and costs nothing (§5).

§3 Ordered sum. halfInsert(q, ζ) = e^{ζX}e^{iq·x}; derivative Σ_j rowB_j · halfInsert(q+q_j, ζ) (`half_deriv`). Product rule over 2k half rows of `blank k` = [(0,1),(0,0)]^k gives `markSum`; at 0, `ordered`, leaves ρ^{dur}e^{slabLog} (`slab_matrix`). Each slice has 2η_k(h) half rows; after /2^l each insertion carries η_k(h)·rowB.

§4 Quantifiers. `PositiveOrders` (OrderZero.lean:24), `GasLimits` (SlabCoefficient.lean:61): `∀ᶠ n, ∀ W u v, ∀ l>0, ∃ c, Tendsto (·) atTop (𝓝 c)`; n indexes t = dt n = 1/(n+1); limit over mesh index i (`gasOrder g (dt n) u v l : ℕ → ℝ`); c depends on (n, W, u, v, l) only. In `gasOrder (t) (u v) (n i)` the `n` is the order (name clash only). Junk 0 when W > w_i harmless (`probe_order` holds eventually, `b.wide`). One n₀ for all (W, u, v, l) is needed and is what Lean states (in the proof n₀ = 2). `OrderLimits` allows different W for u, v; `all_orders` reduces via `test_widen`.

§5 Uniqueness. `Determined.unique`: `sampled_value` identifies ⟨C(u), U(dt n)C(v)⟩ with the full-sequence limit; `tests_ext`/`tests_total` give operator equality (H R = closure of union of levels, `dense_levels`; coherent vectors total in each level). `reciprocal_ext`: U(⌊t(n+1)⌋ dt n) = U(dt n)^{⌊t(n+1)⌋} (`iterate_time`), agrees with V for n ≥ n₀; `Evolution.joint` gives U(t) = V(t) for t ≥ 0. `Determined.full` = sub-subsequence principle. `sample` = ⌊t(t_i+1)⌋₊ + 1. `freeScale` = (1/freeTrace)^{1/(T+1)} depends only on the mesh.

§6 `hamiltonian_of_orders` (OrderHamiltonian.lean:12) hypotheses: `b : Schedule L` (t_i → ∞, L > 0, (w_i+2)/(t_i+1) = L); z > 0, w_j > 0; ‖α_j‖² ≤ 2, β² < 2π; `PositiveOrders (background …)`. Nothing else; charge bound β²‖α‖² ≤ 2β² < 4π derived; selection proved internally. `full_hamiltonian` discharges `PositiveOrders` by `all_positive = positive_of_gas ∘ gas_of_densities ∘ all_densities` (link checked, not content of `all_densities`).

§7 Book l.769–799: 771–775 (D_i at R = 2, k_i, f_i, b_{i,l}, b_{i,0} free), 778 (M, Cauchy, dominated convergence), 780 (uniqueness), 786–799 (charge shift, propagation, positivity, recipe, half-activity end rows, `probe_order`/`GasLimits`/`positive_of_gas`): all true and match Lean.

## Wording (minor)

- F1 (l.778): "for each fixed l≥1, each such pair u,v and t=1/(n+1) for all sufficiently large n" can be read with n₀ depending on (l, u, v), which does not suffice. Replacement: "It suffices that there is $n_0$ such that, for every $n\ge n_0$ and $t=1/(n+1)$, every $l\ge1$ and every such pair $u,v$, the $b_{i,l}$ converge as $i\to\infty$." (Coordinator verified the ambiguity.)
- F2 (l.775): link f_i(1/2) ↔ evolution implicit. Replacement: "Since $D_i(1/2)=V_{a_i}$, we have $f_i(1/2)=\langle C(u),A_i^{k_i}C(v)\rangle=\sum_{l\ge0}b_{i,l}$."
- F3 (l.782): "still requires the positive-order limits" reads as if open; `all_positive` proves them later. Replacement: "The implication `hamiltonian_of_orders` in `lean/toda_lattice/OrderHamiltonian.lean` takes the positive-order limits as its hypothesis `PositiveOrders`. We prove them below."
- N1 (l.506, 639, 660, 707, 897): "refining sequence" never defined (coordinator verified by grep). Lean `Schedule` requires only t_i → ∞ and exact square meshes, not nested. Add: "a sequence of square meshes with $a_i\to0$, not necessarily nested".

## Not checked

Proof of domination (`disc_domination`/`disc_bound`, PhaseGas, PhaseOrder, TwistGas) beyond one numerical row; `stable_steps`/`signed_limit` uniformity (one mesh only); internals of `tests_total`; `test_limit`/`freeElement` (item 2); `select_grid`/`extract`/`positive_times` (item 2); `all_densities`, `dominated_slab`, density limits (items 5–6); Lean build and `#print axioms` (grep: no sorry/admit/axiom in these modules).
