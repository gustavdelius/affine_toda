# item4 · Covariance comparison (c866932) — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. Scripts and outputs: `v2/` (`common.py`, `check1_green.py` … `check5_wick.py`, `*.out`): 85 PASS, 0 FAIL (coordinator recounted). No Viking job. Earlier interrupted files not relied on.

**Verdict: correct.** No proof, formal-statement or build flaw; three low-severity exposition gaps.

| Question | Verdict | Evidence |
|---|---|---|
| Laplacian inverse incl. seams N = 1, 2 vs `SpatialGreen.lean` and book G_a | correct | `check1_green.py`, `check2_symbolic.py` |
| C_a and `point_pair` (`ShiftCov.lean`) | correct | `check1_green.py`, `check5_wick.py` |
| Δ numerator r^{N−h}+r^{N+h} over 1−r^N, common 1/κ | correct | `check1_green.py` (numeric), `check2_symbolic.py` (sympy) |
| Bound for ah ≤ 1/2: constants, sum, uniformity in N, M | correct | `check3_bound.py` |
| Zero extension of missing modes | correct | `latticeImage` (`ImageBound.lean`:54), `wide` |
| `delta_limit` (`DeltaLimit.lean`) | correct | `check4_limit.py`, source |
| `ImageWick.lean` incl. distinct particles at one site | correct | `check2_symbolic.py`, `check5_wick.py` |
| Book 48-continuum-window.qmd l.801–849 | correct, 3 exposition gaps | below |

## Evidence

- Lattice and seams: Lean's gradient (time edges wrap in `Fin N`), Lap = DᵀD, inverted for N ≤ 7, M = 2…8; matches `spatial_green`, book G_a at h mod N and at |Δh| to ~4e-16. Diagonal independent of time row (`wick_row`). N = 1: time edges vanish; N = 2: doubled bond, time part 2−2S. Seam identity reduces to (r⁻¹−r)(1−r^N), valid for all N ≥ 1.
- C_a is the infinite-time lattice Green function: G_a(h) = Σ_n C_a(|h+nN|); large-N inversion agrees. Δ = inv(Lap) − C_a(|Δh|) equals the closed form incl. h = 0, x = y.
- Bound: per-mode 2e^{−j/2L}/(1−e^{−1/L}) held in 2.18 million cases with ah ≤ 1/2 (worst ratio 0.096); also the sharper 1/j version in `SlabLimit.md` and the summed bound in `delta_bound`. Depends only on L. ah ≤ 1/2 is needed: beyond it the bound fails and Δ_a(h = N−1, x = y) grows like log N (0.31, 0.54, 0.76 at N = 10, 40, 160).
- Continuum limit: book formula = sum over time images n ≠ 0 of the closed-form Dirichlet-strip Green function to 1e-31 (L = 3/2, 2/3, √2). Lattice Δ_a converges at O(a²) (L = 3/2, 2/3), incl. diagonal and s = 1/2. |p_j| ≤ |q|/√j; p_j → q sin(νX)/√(Lν).
- `delta_limit`: ordinary convergence of real Δ(x_i, y_i) along a `Schedule`, requires dist·a → s, coord·a → X, Y, dist·a ≤ 1/2 eventually; limit sum summable (not junk 0); coincident sites allowed.
- Wick identity exact for two and three particles at one site, two coincident pairs, a pair separated by > N/2. `wickInteraction` excludes by particle index (`Sites.lean`:99–100), correct; excluding by site would change the exponent by 0.3–2.2 in tests.
- Hypotheses satisfiable downstream: book l.889 / `SlabLimit.md`:7 take 0 < t < 1/2, k = ⌊t/a⌋+1, so eventually ka ≤ 1/2. `code/check_toda_lean.py`:44 and `AuditImages.lean` cover all eleven modules.

## Exposition gaps (low severity)

1. l.833 skips the step to the exponential bound. Replace: "Indeed $\omega_j\ge j/M$ gives $2/(M\kappa_j)\le 1/j\le 1$ and $N\omega_j\ge j/L$. Since $N-h\ge N/2$ and $N+h\ge N$, the two powers in the numerator are at most $e^{-j/(2L)}$ and the denominator is at least $1-e^{-1/L}$." (Coordinator verified: ω_j = 2 arsinh sin(πj/2M) ≥ 2j/M, N/M = 1/L.)
2. l.834 "For $ah\to s$, …": add "with $ah\le1/2$" (the condition `delta_limit` needs; arguably implied by the preceding sentence).
3. l.848 "It converges when the scaled separations and positions converge": `imageLog_limit` also needs $ah_{ij}\le1/2$ eventually; write "It converges when, in addition, …".
4. Cosmetic, l.~817: the "time operator" already includes the spatial eigenvalue (same wording in `SlabLimit.md`).

## Not checked

- Lean build / `#print axioms` for `AuditImages.lean` (covered by the coordinator's Viking build 39535618).
- Internal proofs in `SineResolution.lean` beyond numerical agreement of the inverse.
- Downstream use in `WickDensity.lean`, `RatioBound.lean`, `InteriorLimit.lean`, `EndpointBound.lean`; the coherent-vector shift formula; whether this G is the Wick reference of the lattice Toda measure (items 1, 5, 6).
- Existence of a `Schedule` for rational L (item 1).
