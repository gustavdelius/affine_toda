# item5 · Regrouping (3c8b285) — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). The subagent could not write files outside scripts, so the coordinator saved its final report here verbatim in substance.

Scripts (written from scratch, not the earlier `check*.py`): `r5_toy_taylor.py` → `r5_toy_taylor.out` (13 PASS, 0 FAIL); `r5_regroup.py` → `r5_regroup.out` (42 PASS lines, 0 FAIL). No Viking job, no Lean.

## Verdict table

| Claim | Verdict |
|---|---|
| Sum over ordered choices / 2^l l! equals the Taylor term b_{i,l}, including repeated choices on one half row | correct |
| Insertion formula (book l.868–871) equals `slab_change` (SlabChange.lean:37), including the row receiving the charge | correct |
| Lean `slabLog = response + pairsLog` (SlabWeights.lean:27–48) equals the coherent-shift recursion | correct |
| Endpoint multiplicities 1,2,…,2,1 (`copies`, RowCount.lean:12; `count_blank`), η_k = copies/2 | correct |
| Opposite bra and ket signs in E_i (book l.858; `endTerm`, SlabChange.lean:23) | correct |
| a^{2l}, 1/l!, species sum (`interval_sum`, IntervalSum.lean:13; `intervalDensity`, WickDensity.lean:38) | correct |
| Periodic pair sum excludes equal indices (`weightAt`, Species.lean:24 uses `univ.erase i`; `wickInteraction`, Sites.lean:99); image correction keeps its diagonal (`imageLog`, ImageWick.lean:15); consistent with `wick_open`, `periodic_weight` | correct |
| Book l.851–878 sentence by sentence | correct, minor exposition flaws |
| Lean hypotheses of `interval_sum`: only `k ≤ m.T` and arbitrary nonnegative `GasData`; nothing vacuous | correct |

## Evidence

- `r5_toy_taylor.py`: model-free toy (6-dim space, commuting diagonal vertices, gaps 1,0,1,0,… as in `blank k`). Exact truncated power-series Taylor coefficients (no product rule) match ordered sum / 2^l l! for k = 1..3, l = 0..3; Σ_l f^{(l)}(0)/2^l l! reproduces the operator with e^{X/2} on each half row (the physical activity).
- `r5_regroup.py`: N = 5, M = 4, sine modes, ω_j = 2 arsinh sin(πj/2M), κ = 1/r − r, G explicit inverse of the cylinder Laplacian, 2 species with 2-component charges, random u, v.
  - Lean `slabLog` matches a direct simulation of C(v) ↦ e^{−v·p−‖p‖²/2} C(v+p) on 40 random slabs (zero gaps, repeated charges); insertion formula also holds.
  - For (k,l) = (1,0..3), (2,1..3), (3,1..2), (4,1..2) (k = 4 = N−1 maximal), four routes agree to 1e-11: brute force over ordered (half row, site, species) choices; multinomial Π_b X_b^{n_b}/n_b!; Lean's `ordered`/`slabCoeff` recursion; the book's a^{2l} Σ_z f_a(z) over all site tuples including repeats.
  - Four deliberate errors detected: flipped ket sign, endpoint weight 1, G sum including i = j, Δ sum without diagonal.
- Sign derivation: C(v) ∝ ground · e^{i√κ v·Bx}, inner product conjugate-linear in the bra, so ⟨C(u), e^{iqx} C(v)⟩ = exp(u·v + u·p − v·p − ½‖p‖²): opposite signs genuine, matrix element real positive.
- Pair counting: successive insertions give Σ E_i − ½ Σ_{ij} C_ij q_i·q_j (D_h symmetric; norm terms supply the diagonal). Wick factors e^{G_ii‖q_i‖²/2} in `rowB` at row 0 equal those at row h_i (`wick_row`), giving off-diagonal G by index plus the full Δ.

## Flaws (all exposition, low severity)

1. Overloaded symbols over l.776–866: `p_i` = left inverse (l.535/776) and particle shift (l.855); `D_i(ζ)`/`D(z)` analytic family vs `D_h` mode propagation; `e_i` embedding beside `E_i`; three different f's (f_i(ζ), f_i(x), f_a(z)); `z_i` sites vs activity scale z; `B` = sine change, domination constant, and in B_L; `i` indexes meshes and particles. Suggested: "Denote their shifts by $s_i$", propagation $\Lambda_h$, so $E_i=u\cdot\Lambda_{k-h_i}s_i-s_i\cdot\Lambda_{h_i}v$.
2. l.859 "take the first gap to be zero if $h_i>k$": "first gap" undefined. Replace: "If $h_i>k$, read $D_{k-h_i}$ as $D_0$; the corresponding weight $\eta_k(h_i)$ vanishes."
3. l.876 "Apply the Wick identity above" silently uses that the Wick factor of a row activity is the same on every row. Add: "The Wick factor of a row activity is $e^{G_{ii}\lVert q_i\rVert^2/2}$, the same on every row."
4. Book $1\le k<N$ vs Lean `k ≤ T` (Lean also allows k = 0, trivially): consistent, no change.

## Not checked

- Lean coherent-vector identities `shift_coherent`, `reference_state` (factor ‖V_{a,0}‖^h), `test_inner`: derived by hand only.
- Whether `sample b.t t i` = ⌊t/a⌋+1 (`ticks + 1`; `ticks` not inspected); embedding step in `probe_order` (item 3).
- G for N = 1, 2 (seam), all limit and domination statements (items 4, 6).
- Lean build, `#print axioms`.
