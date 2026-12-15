# upstream_stab · Stability and short-time comparison (48:462–531) — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. Snapshot 3c8b285. No Viking job. One Python process at a time, 2 GB cap, Hilbert dimension ≤ 576.

Files: `diag_A.py/.out` (3 PASS), `stab_check3.py/.out` (92 PASS, 2 FAIL = over-strict truncation thresholds, + summary line), `bessel_sentinel.py/.out` (2 PASS), `free_trace_check.py/.out` (8 PASS + summary). `stab_check2.*` superseded (negative control, below). Old `stab_check.py`, `out_n24.txt` from the interrupted attempt.

**Verdict: correct.** No proof, Lean or build flaw; the old FAIL was a script bug; two optional exposition remarks.

| Item | Verdict |
|---|---|
| Old `FAIL [A] (i)` in `out_n24.txt` | script bug (quadrature too coarse); identity holds |
| e^B Tr T^N / Tr K^N = Ξ_a (`thermal_eq`, `thermal_limit`) | correct |
| ρ(K)^N/Tr K^N ≤ ρ(V_a)^N ≤ ‖V_a‖^N ≤ Ξ^± (`radius_bounds`, `norm_gas`, `comparison_free`) | correct |
| ‖V_a^m‖ ≤ e^{Cma} (`stable_steps`, `toda_stable`) | correct |
| ‖V_a^m − V_{a,0}^m‖ ≤ (2/R)e^{C_R ma} via Schwarz (`comparison_time`, `short_time`, `short_limit`) | correct |
| Free trace bounds (`free_ceiling`, `trace_bound`, `partition_bound`, `share_bounds`) | correct |
| Book 462–531 | correct; optional E1, E2 |

## 1. The old FAIL

Case A of `stab_check.py`: N = 1, 2 interior sites, a = 1, Wick activities 3.654, 0.986 per site, B = 9.28. For N = 1 the identity is e^B Tr T = E_ν[exp Σ_l b_l e^{iq_l·x}] (the occupation series). `diag_A.out` (coordinator read it): series K = 9 → 347.323616288848; K = 14, 20, 26 → 347.323626909135. Gauss–Hermite 24 nodes → 302.337365076495 (exactly the old "trace side"); 48 → 343.04; 96 → 347.306; 160 → 347.3236086; 240 → 347.323626902086 (matches series to 2e-11). Cause: integrand modulus up to e^B ≈ 1.07e4 against result 347 (≈ 31× cancellation) and frequency content up to n|q| ≈ 25; 24 nodes under-resolve (13% low). Nothing in book or Lean implicated.

## 2. Independent checks (`stab_check3`)

Model from Lean definitions: `Cylinder.lean:20-55` (gradient incl. walls; N = 1 no time bond, N = 2 counted twice); `SliceRatio.lean:9-12` (rowLaw Gaussian, covariance `green 0 W`); `Sites.lean:60`, `wickFactor`/`wickFugacity` (activity a²·n·z, Wick factor exp(C_uu‖q‖²/2) with the **cylinder** Green diagonal); `Gas.lean:40-44`, `Waves.lean:37`, `PeriodicTrace.lean:36-40`.

Cases: A′ N = 1, 2 sites, opposite-sign species; B N = 2 (seam), 2 sites; C N = 3, 2-component field, two vector charges, L_t = √2; D N = 4, one site, ‖q‖² = 3.38.
- Thermal identity: A′ 8.715872681 vs 8.715872771 (quadrature-limited 1e-8); B 3.011112338069 vs …044; C 9e-9; D 1.354781078628 both. Series checked against the definition (ordered words, pairs k ≠ l) at orders 0–3.
- Split gas: e^B Tr A^N/Tr K^N = Ξ^± in all cases (Bessel resummation I_n(b); direct ± sums where small).
- Chain (case D): 0.99485 ≤ 1.34951 ≤ 1.37974 ≤ 1.38499 (Ξ = 1.35478). All cases: ρ(T) ≥ e^{-b}ρ(K); A ≥ 0; overlaps ∫e^{ikx}M² dν real and ≥ e^{-b}e^{-kCk/2} (30 random k).
- Stability ‖V_a^m‖ ≤ e^{Cma}, C = log Ξ^±/L_t, m = 0..3N+1.
- Disc, R ∈ {1.5, 2, 3, 5}, m ≤ 2N+1: D(0) = V_{a,0}, D(1/R) = V_a; sup_disc ‖D(z)‖ ≤ ‖V^±_R‖, ‖V^±_R‖^N ≤ Ξ^±_R; vector Schwarz ‖g(z)‖ ≤ |z| max_{|w|=1}‖g(w)‖ for g = D^m − D(0)^m; ‖V_a^m − V_{a,0}^m‖ ≤ (2/R)e^{C_R ma}.
- Free trace (`free_trace_check`): Tr K^N = ρ(K)^N Π(1−r_j^N)^{-1} (`trace_bound` with equality); Π(1−r_j^N)^{-1} ≤ exp(e^{-P/L}/(1−e^{-P/L})²); e^{-cost} ≤ ρ^N/Tr K^N ≤ 1.
- Negative control: `stab_check2` used the one-row Green diagonal for Wick factors and broke (i) at N = 2 (2.789 vs 3.272): "Keep the Wick factors for this cylinder" (l.488) carries weight; Lean keeps them (`row_activity`, Thermal.lean:12-15).

## 3. Derivations / Lean reading

- Ξ^± = `balancedGas` (SignedGas.lean:13): q → q, −q each with activity w/2; total Wick activity unchanged (`split_sum`).
- Upper bound: split-gas half multiplier exp(½Σb(cos qx − 1)) = modulus of original (`split_row`); `abs_op` (AbsKernel.lean:42) |⟨y,Tx⟩| ≤ ⟨|y|,A|x|⟩ ⇒ ‖T‖ ≤ ‖A‖; A = ∫|u_p⟩⟨u_p| ≥ 0, ‖A‖^N ≤ Tr A^N (`gram_trace`, PositiveTrace.lean:72); cyclic trace ⇒ ‖V_a‖^N ≤ Ξ^± (`norm_gas`).
- Lower bound: ⟨v_p,u_q⟩ = ∫e^{i(q−p)x}M² dν = e^{-b}×(positive Gaussian terms) ≥ e^{-b}⟨v⁰_p,u⁰_q⟩; iterate ⇒ ρ(T) ≥ e^{-b}ρ(K) (`comparison_free`, FreeOrder.lean:62); e^{-Nb} cancels e^B (B = Nb, `mass_time`).
- Stability: ‖βα_j‖² ≤ 2β² < 4π (`toda_stable`, StableSteps.lean:56-71); `signed_limit` gives Ξ^± convergence along any square meshes with a_k → 0 (no nesting); bounded ⇒ Ξ^± ≤ e^{CP}; ‖V^n‖ ≤ (Ξ^±)^{n/N} = e^{Cna} (`time_bound`); quantifiers ∃C ∀k ∀n (uniform).
- Short time: `discStep m G z` = freeScale·e^{zX_G/2}Ke^{zX_G/2}, G = `enlarge g A`; `disc_rescale` discStep(G, 1/A) = normalizedStep g; `disc_zero` discStep(G, 0) = (Tr K^N)^{-1/N}K; Lean's A = book's R, discStep = book's D(z).
- Phase argument: for |z| ≤ 1, |e^{zAX/2}|²e^{-Ab} = exp(Re(zAX) − Ab): complex-activity gas with coefficients zAb/2 on q, z̄Ab/2 on −q, moduli ≤ balanced activities (`twist_eq`, `twist_bound`, TwistGas.lean); `phase_gas` term-by-term; `phase_overlap`/`phase_compare` (PhaseOrder.lean:22-55) via `gram_compare` ⇒ ‖D(z)^n‖ ≤ e^{Cna} on the disc (`disc_power`), C from `stable_steps` for balancedGas G.
- Schwarz: `family_schwarz` (AnalyticStep.lean:54) uses Mathlib `Complex.dist_le_div_mul_dist_of_mapsTo_ball`: f holomorphic on the unit disc, f(ball(0,1)) ⊆ closedBall(f(0), 2M) ⇒ ‖f(z) − f(0)‖ ≤ 2M|z|; 2M from ‖D(w)^n‖ + ‖D(0)^n‖; `family_diff` analyticity. At z = 1/A: 2e^{Cna}/A. Constant and disc correct.
- Topology: `short_time`: ∀ε ∃δ ∀k,n: n·a_k ≤ δ ⇒ ‖V^n − V_0^n‖ < ε (A > 2e/ε, δ = 1/(C+1)); the difference → 0 in operator norm on each slice, uniformly in the mesh; nothing about V_0^n alone (only strongly → 1); slices not identified across meshes (l.531 says so).
- Thermal: `thermal_eq` (Thermal.lean:27) = `cyclic_trace` + Z = e^{−Σ Wick activities}·`latticeXi`; `thermal_limit` carries finite-volume hypotheses (edge condition, β² < uv α, β² > 0), consistent with the book.

## 4. Exposition (optional, low)

- E1 (l.498) "Hence ‖T_a‖ ≤ ‖A‖" is an equality: M = |M|U, M̄ = U*|M|, K real symmetric ⇒ T_a*T_a = M̄K|M|²KM = U*A²U (coordinator re-derived), numerically ~1e-16. Optional: "Hence ‖T_a‖ ≤ ‖A‖; in fact T_a^*T_a is unitarily equivalent to A², so equality holds."
- E2 (l.506) "converges along any refining sequence of square meshes": `signed_limit` needs only a_k → 0 with (T_k+1)a_k = L_t, (W_k+2)a_k = L; optional "along any sequence of square meshes with a → 0" (same as item3 N1). C, C_R depend on the sequence; book's "along the sequence" fine.

## 5. Not checked

`square_limit`/`below_two_pi` (input only); internals of `normalization`, `free_trace`, `step_trace`, `transfer_vacuum`; proofs of `gram_compare`, `radius_compare`, `Pair.vacuum`, `potential_bound`, `disc_bound` (statements only); Lean elaboration; literature (none claimed); uniformity along an actual refining sequence (single small lattices).
