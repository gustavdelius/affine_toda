# item2a · Free modes and exact free normalization — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. Snapshot 3c8b285 (HEAD 25c8eb8, no differences in lean/ or part9-foundations/). No Viking job; Lean read, not elaborated. Grep of the 29 chain files: no sorry, axiom, native_decide, implemented_by, opaque. `audit-freemodes.txt`, `audit-uniqueness.txt` list only propext, Classical.choice, Quot.sound for `Model.onto`, `exact_share`, `share_limit`, `free_evolution`.

**Verdict: correct.** Book 48:587–637 and 735–767 and the Lean chain `SineModes` → `FreeEvolution`; three minor exposition points.

## Verdicts

| Claim (book line; Lean) | Verdict | Evidence |
|---|---|---|
| Sine modes, eigenvalues 4sin²(θ_j/2), θ_j = jπ/N_x, distinct, orthonormal per component (48:589–597; `SineModes.eigen`, `SineBasis.basis`) | correct | s2b (a); `laplacian 0 W` = 2f−left−right (T = 0, time terms cancel, Walk.lean:54); coord j = j+1, width W+2 = N_x |
| ω_j = 2 arsinh sin(θ_j/2), 2+λ_j = r_j⁻¹+r_j (48:593, 600; `SineRates.rate` = `eta (gap j)` = 2 arsinh(gap/2)) | correct | s1; s3 (Lean indexing) |
| Completed square, Kh = ρh, κ_j = r_j⁻¹−r_j, Gram e^{u·v}, KC(u) = ρC(ru), SC(u) = C(−u) (48:598–614; `GroundForm.square`, `CoherentRow.gram/evolution/reflect`) | correct | s1 (symbolic, one mode); s2b (f)(g)(h) Nystrom quadrature, Nx = 2, 3; ρ = ∏(1−r_j)^d since λ_j r_j = (1−r_j)² |
| Coherent vectors total (48:614; `CoherentRow.total` via `PacketTotal`) | correct | argument checked step by step: Fourier uniqueness for f̄h dν; u ↦ √κ u onto |
| Occupation isometry; K multiplies by ρ∏r^n; parity (−1)^{Σn}; ‖K‖ = ρ (48:616–620; `Model.diagonal/parity`, `FockNorm.norm_eq`) | correct | s5 (1)(2); s2b (c)(j) Nystrom spectrum ρ∏r^n, parities (−1)^{Σn} |
| 1 ≤ Tr K^N/ρ^N ≤ ∏(1−r^N)^{−d}; exp(−dq*/(1−q*)²) ≤ F_a ≤ 1; j/L ≤ ω_j/a ≤ jπ/L; arsinh, log bounds (48:622–635; `FreeHeat.share_bounds`, `cost` = card R·q/(1−q)²) | correct | s3 (P = √2, Nx, N ≤ 39, d = 1, 2) |
| Onto at fixed mesh via peak polynomial P_m (48:737–747; `ModePeak`, `FullModes.Vanishes.unique`, `Model.onto`) | correct | s5 (3)(4)(5); Lean follows the book (u = 1, then dominated convergence) |
| Tr K^N = ρ^N∏(1−r_j^N)^{−d}, F_a = ∏(1−r_j^N)^d (48:749–752; `ExactHeat.trace_eq`, `exact_share`) | correct | s3 Gaussian determinant incl. seam N = 1, 2, Nx = 2..10, N = 1..9, d = 1..3, max log diff 2.8e−14; s2b (d)(k); Lean `tr` basis-independent by `Pair.diagonal` |
| F_a → e^{dB_L}, F_a^{ka} → e^{tdB_L} (48:754–758; `HeatLogs.logs_limit`, `HeatLimit.share_limit/norm_limit`) | correct | s4 at L = 3/2, 2/3; B_L vs mpmath (q;q)_∞ |
| ⟨C(u),G^kC(v)⟩ → exp(tdB_L + Σu_jv_j e^{−tν_j}) (48:760–763; `FreeTestLimit.test_limit`, `freeElement`) | correct | s4 at t = 1/√2, e/3, d = 2; s2b (i) at fixed mesh |
| Whole sequence: operator norm at t > 0, strong at 0 (48:765; `FreeEvolution.free_evolution`) | correct | s4 (diagonal in occupations; sup of multiplier difference → 0 at t > 0; at k = 1 distance to identity ≥ 1, so only strong at 0) |
| Script citations (48:637, 767) | correct | every cited Lean file in `MODULES` of `code/check_toda_lean.py` (not run) |

## `free_evolution` (FreeEvolution.lean:31–37)

Hypotheses: `b : Schedule L`, finite R. Conclusions: ∃ U with `GridLimit` (varying vectors, every f → ∞, all t ≥ 0), `PositiveTimes`, `Evolution`, U(t) compact for t > 0, explicit matrix elements for t > 0, every W, real u, v. Matches the book; mode index preserved under widening; `frequency L j` = (j+1)π/L = book's ν_{j+1}.

Vacuity/junk: none. `Schedule.rational p q` (SubsequenceToda.lean:52) for every positive rational L; none for irrational L. `freeScale` real power of 1/freeTrace > 0 (`freeTrace_spec`); `termLog` = log(1−r^N), 0 < r^N < 1; `frequency` divides by L > 0; `logProduct` summable tsum; `Model` fields constructed by `model_exists`; `Classical.choice` harmless (embedding fixed on a total family); `empty_step`: free step = (Tr K^N)^{−1/N}K = V_{a,0}.

## Flaws (exposition, minor)

1. 48:603 "Kh=ρh for a constant ρ>0" reuses ρ (spectral radius at 48:576–579; leading eigenvalue at time one 48:552; limit in ρ ≥ 1 at 48:654); reconciled only at 48:620. Replacement: "Thus h(x)=… obeys Kh=ρh with ρ=∏_j(1−r_j)^d, since λ_j r_j=(1−r_j)^2; we show below that ρ=ρ(K)=‖K‖." (Coordinator verified the wording at 603.)
2. 48:737–747: the occupation-space vector is called x, while x_j are row coordinates earlier in the section; rename to y or z.
3. 48:754–765 "the whole sequence" means a `Schedule L`, only rational L (same as item1 Flaw 1).

## Scripts (coordinator recounted)

- `s1_symbolic.py`: 10 PASS (sympy, one mode).
- `s2b_brute.py`: 27 PASS lines, 2 FAIL: Nx = 4 checks (f) Gram and (i) matrix element at 16 nodes per axis — quadrature resolution. `s2c_quadrature.py`: Nx = 4 Gram error 2.2e−3 → 5.9e−6 → 1.2e−8 → 1.9e−11 at 16, 24, 32, 40 nodes (its "FAIL" count of 1 is the word inside its PASS line). Nx = 4 spectrum and trace pass at ~1e−6.
- `s3_trace_bounds.py`: 9 PASS (exact trace by Gaussian determinant, spectral radius, every inequality of 48:622–635, Lean indexing; harmless overflow warning).
- `s4_continuum.py`: 15 PASS (L = 3/2, 2/3: ω_j/a → jπ/L at O(a²); F → e^{dB_L}; matrix elements; norm convergence t > 0; strong but not norm at 0).
- `s5_totality.py`: 5 PASS (monomial Gram, multipliers, peak polynomial, dominated limit).
- Thresholds in s4 (ω rate, strong-at-zero) and s5 (dominated limit) were loosened once after the first run; values converged monotonically at expected rates (O(a²), N^{−1/2}). `.out` files hold the final runs. (Disclosed by the referee.)
- `s2_brute.out` is from the interrupted attempt.

## Not checked

Lean elaboration; tactic internals of `PacketTotal`/`VertexTotal`, `GramIsometry`; dependencies from items 2b/3 (`Pair.vacuum`/`gram_trace`, `trace_factor`, `select_grid`, `Determined.full`, `positive_times`, `compact_limit`) beyond their combination in FreeEvolution.lean; the m_i(k,n) bounds of 48:690–700 on their own.
