# item7a · Book integration and consistency (handover item 7 without prior art) — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. HEAD 25c8eb8 (book, Lean, code identical to 3c8b285). No Viking, no Lean.

## Scripts (this directory)

| Script | Checks | Result |
|---|---|---|
| `conventions_check.py` (new) | covariance slope (1/2π) log r; ± pair integrable iff ‖q‖² < 4π; β² < 2π & ‖α‖² ≤ 2 ⇒ ‖q‖² < 4π (converse false); β²_UV(a₁⁽¹⁾) = 2π (47:16); completed square at 48:600; free row kernel eigenvalues ρ, ρr, ρr² (quadrature, r = e^{−√2/3}); ω_j/a → jπ/L > 0 (sign of H) | all PASS, 0 FAIL |
| `gap_map_check.py` | re-implements read-only the classifier `code/figures/ch45_f33_gap_map.py:41-46` on the table at fc73246 and 3c8b285 | 2 FAIL: H4/H5 unclassified; tracked SVG stale |
| `check_paths.py` | every inline-code path in ch. 45–50, App. C, E exists; every Lean identifier cited in ch. 46–48 defined in a file cited on that line and audited | 236 paths, 40 PASS, 3 FAIL (all artifacts, below) |
| `label_diff.py` | thm/prp/lem/cnj of Part IX and App. E, fc73246 vs 3c8b285 | 2 NEW [Theorem] (`thm-subsequence-vacuum`, `thm-full-vacuum`); 2 wording-only (`thm-coulomb-gas`, `thm-cluster-bound`); no relabels |
| `python3 check-refs.py` | repository checker | all PASS; existing WARN citation.qmd:11 |

## Verdicts

| # | Question | Verdict |
|---|---|---|
| A | Scope statements (45 abstract, H4/H5; 48:438; 50 U6, table, C2, C3, conclusion; E:62) vs theorems and Lean | correct in substance; nothing claims simplicity, continuum correlations, infinite volume, β² ≥ 2π or irrational L; omissions A1–A5 |
| B | Stale text from conditional versions | correct in ch. 45–50, App. E (searched "conditional", "assum", "if the limits", "GasLimits", "PositiveOrders", "awaiting", "not yet"; 48:585, 48:782 describe hypotheses discharged later); outside: B1–B3 |
| C | Upstream conventions 46, 47 | correct; minor C1, C2 |
| D | [Theorem] labels | consistent with README meaning; keep only if items 1–6 pass |
| E | Lean/code paths, names, audits, module guide, code/README | correct; minor E1–E3 |
| F | Coordinator triage (a) gap map | confirmed real |
| G | Coordinator triage (b) three FAILs | confirmed artifacts |

## Flaws (ranked)

### F (medium; build + exposition) gap-map figure broken and stale
- 45:79-80 begin "proved on the lattice"; the classifier at `code/figures/ch45_f33_gap_map.py:41-46` does not recognise it, `status[4]` unset; rerun reports FAIL at l.59 and KeyError at l.68. Introduced in `312b953` (replaced "closed: @thm-krein-transfer …"); 3c8b285 kept it.
- Tracked SVG last regenerated at `61a4626`: H4/H5 green, square in ch. 46 only; new cells also cite ch. 48 (`sec-reflected-kernel`, `thm-full-vacuum`), already a column. fig-alt 45:72 "H3, H6, H7, H9, H10 and H12 are orange, the rest green".
- Recommendation (editorial): partly closed (orange). Continuum results only for β² < 2π (not whole H3 window), finite volume, site-by-site Wick coupling profile, not identified with continuum correlations, and resting on H3's continuum limit, itself orange and awaiting check.
- Replacement 45:79-80:
  `| H4 | Hilbert space and Hamiltonian | partly open: closed on the lattice (@thm-krein-transfer); countable continuum reconstruction in @sec-reflected-kernel; for $\beta^2<2\pi$, in finite volume with site-by-site Wick ordering, a closed, densely defined Krein self-adjoint continuum Hamiltonian on every refining sequence of square meshes (@thm-full-vacuum, awaiting independent check); $2\pi\le\beta^2<\beta^2_{\rm UV}$, identification with the continuum correlations and infinite volume open |`
  `| H5 | reality of the vacuum energy | partly open: closed on the lattice (@thm-vacuum-energy); for $\beta^2<2\pi$ a real continuum vacuum energy in finite volume, minimal in real part among the eigenvalues (@thm-full-vacuum, awaiting independent check); non-degeneracy of the vacuum, $2\pi\le\beta^2<\beta^2_{\rm UV}$ and infinite volume open |`
- fig-alt 45:72 last sentence: "Row H11 is red, H1, H2 and H8 are green, and the rest are orange."
- Then the editor reruns `code/figures/ch45_f33_gap_map.py`. Alternative: add "proved on the lattice" to the tuple at script l.43; fig-alt and SVG change either way.

### A1 (medium; overstatement by omission)
45:80 "Real vacuum energy in the finite-volume limit in @thm-full-vacuum" lacks β² < 2π (H4 row states it); reads as covering the whole H3 window. (Coordinator verified.) Fixed by F replacement.

### A2 (medium) new theorems never flagged as unchecked
App. E:3 says it generally; 45:78, E:63, 51:46 flag the Euclidean results; 45:65, 45:79-80, 48:438, 50:89/109/125/133, E:62, 48:916 do not flag the two new theorems; 48:916 "The window results are new here …" does not cover them. Replacements:
- 48:916: "The window results and the Hamiltonian theorems of @sec-time-limit are new here and have not yet been independently refereed (open problem 1 of @sec-open-problems)."
- 48:438 after the @thm-full-vacuum sentence: "It has not yet been checked independently."
- 45:65 replacing the @thm-full-vacuum sentence: "For $\beta^2<2\pi$, in finite volume and with site-by-site Wick ordering, every refining sequence of square meshes at unit Wick reference circumference gives the same Krein self-adjoint continuum Hamiltonian with a real vacuum energy (@thm-full-vacuum; awaiting independent check). Identification of the correlations, simplicity of the vacuum and the window $2\pi\le\beta^2<\beta^2_{\rm UV}$ remain open."
- E:62: "**[Theorem]** For $\beta^2<2\pi$ and $\lVert\alpha_j\rVert^2\le2$, with site-by-site Wick ordering at unit reference circumference, every refining sequence of square meshes at fixed spatial length gives the same compact evolution at positive times, a closed, densely defined Krein self-adjoint Hamiltonian and a real vacuum energy minimal in real part among eigenvalues, the limit of the lattice vacuum energies. These proofs have not yet been checked independently (@thm-subsequence-vacuum, @thm-full-vacuum)." Consider moving after E:63. (Rational L: item1.)

### A3 (low) coupling profile not stated
Hamiltonian uses the same site-dependent Wick factors (48:478; Lean `m.fugacity g (0,i)`, Thermal.lean:17-20), i.e. coupling vanishing at the walls (47:77). 45:65, 45:79-80, 50:125, E:62 omit; covered by replacements.

### A4 (low; understatement) 50:125 (C3)
Omits "Krein self-adjoint" though (C3) (part1-background/04-non-hermitian.qmd:152) asks for self-adjointness for a possibly indefinite form (coordinator verified the omission). Replacement: "For $\beta^2<2\pi$ there is a finite-volume continuum Hamiltonian, Krein self-adjoint, on every refining sequence of square meshes, with a real vacuum energy (@thm-full-vacuum, awaiting independent check)." No continuum Θ-symmetry is claimed (correct).

### A5 (low) 45:65 "along the full sequence of refining square meshes" → "every refining sequence" (coordinator verified wording).

### B1 (medium; omission) Outlook not updated
`git diff fc73246 3c8b285 -- outlook` empty (coordinator verified). Open problem 1 (51:46) omits the Hamiltonian result and what it leaves open. Add: "For $\beta^2<2\pi$ a finite-volume continuum Hamiltonian exists along every refining sequence of square meshes (@thm-full-vacuum), awaiting independent check. Open are its extension to $2\pi\le\beta^2<\beta^2_{\rm UV}$, the identification of the continuum correlation functions with thermal traces of this Hamiltonian, which needs trace or insertion estimates beyond operator-norm convergence, and the simplicity of its vacuum."

### B2 (low) ch. 48 introduction
48:3-9 cover only the window. Add learning goal "- Follow the passage from the Euclidean limit to a finite-volume Krein-space Hamiltonian for $\beta^2<2\pi$ (@thm-full-vacuum)." and to 48:9 "The last two sections pass from the Euclidean limit to a Krein-space Hamiltonian (@thm-subsequence-vacuum, @thm-full-vacuum)."

### B3 (low) `code/README.md:85`
"conditional continuum Hamiltonian and vacuum" reads stale; suggest "… the conditional Hamiltonian criterion, … subsequential Toda Hamiltonian and vacuum (`thm-subsequence-vacuum`), … full-sequence evolution and vacuum energy at small coupling (`thm-full-vacuum`)."

### C1 (low) 48:506 unstated generalisation
"Hence $\Xi_a^{\pm}$ converges" applies @thm-below-2pi, stated "for every affine algebra" (47:217-221; coordinator verified); the split gas (±q_j, halved activities) is not an affine-root gas. Valid: proof uses only γ_k = ‖q_k‖²/4π < 1; `Toda.NN.Grid.finite_volume` (FiniteVolume.lean:41-50) takes arbitrary α with ‖α‖² ≤ 2. Add: "The proof of @thm-below-2pi uses only $\lVert q\rVert^2<4\pi$ for each charge, and `Toda.NN.Grid.finite_volume` takes arbitrary real vectors of squared norm at most two."

### C2 (low; notation)
46:28, ch. 47: $C_a$ = periodic cylinder covariance (Wick reference); 48:812-847 reuse $C_a(h;x,y)$ for the open contraction and call the periodic one $G_a$. Rename (e.g. $\Gamma_a$) or state $G_a(0;x,x)=C_a(u,u)$. Other overloads: C (506, 689); D (523, 576, 648, 715, 791); κ (β²/4π at 424, mode precision at 603); ρ (603 vs ρ_{a,l} 891).

### E1 (low) `hamiltonian_subsequence` (SubsequenceToda.lean:24, audited AuditCommon.lean:82) not named in the book; name it at 48:731 with `Schedule.rational` (SubsequenceToda.lean:52).
### E2 (low) `Schedule.rational` is a `def` without audit line; 48:731's "checks … the explicit meshes" true only through compilation; optionally add `#print axioms Toda.Cylinder.Sine.Schedule.rational` to AuditCommon.lean. (Item1's Viking job 39535999 printed its axioms: standard three.)
### E3 (low; optional) `lean/toda_lattice/README.md` opening (l.1-29) does not point to FullHamiltonian.lean; ~20 modules cited in ch. 48 not named in the guide (ChargeShift, SlabMatrix, DiscOrders, TestSelection, RowCount, WickDensity, IntervalSites, SiteGaps, SineBasis, FockRow, …).

## A. What Lean proves (basis)
`full_hamiltonian` (FullHamiltonian.lean:11-34): Schedule L (FreeContinuity.lean:11-16), 0 < z, 0 < w_j, ‖α_j‖² ≤ 2, β² < 2π ⇒ PositiveTimes, GridLimit (incl. varying vectors), U(t) compact t > 0, Evolution, Reflects U (S R), dense domain, closed graph, graph = Krein-dual pairs, real E₀ with unit eigenvector, −(t_i+1)·log scaledRadius → E₀, E₀ ≤ Re E for eigenvalues. scaledRadius = rowScale·ρ(rowStep), rowScale = (e^{ΣB}/Tr K^N)^{1/N} (StableSteps.lean:11, NormGas.lean:53, RadiusBounds.lean:13) = ρ(V_a) of 48:490. Generator sign (Hamiltonian.lean:34-36): U = e^{−tH} as at 48:554, 709. `same_evolution`: any GasData with ‖charge‖² < 4π, two schedules at same L, GridLimits agree for t ≥ 0. Nothing on simplicity, correlations, traces, infinite volume, β² ≥ 2π. Book sentences 45:65, 79-80; 48:438, 709, 733, 885, 902; 50:89, 109, 124-125, 133; E:62 are within it apart from A1 and rational L. "Among eigenvalues": compact U(t) ⇒ compact resolvent ⇒ point spectrum only (inferred, not checked in Lean).

## C. Conventions (conventions_check.out)
Covariance slope 0.159169 vs 1/2π = 0.159155 (r = 32..64); β_SG² = 2β² (01-introduction.qmd:132), a₁⁽¹⁾ β²_UV = 2π, so 48:438 and 47:225 correct; ‖q‖² < 4π follows (48:506; FullHamiltonian.lean:30-34); Wick reference consistent (46:30, 48:488, 48:816, Lean dt n = 1/(n+1)); sign of H consistent with U = e^{−tH} and E₀ = −a⁻¹ ln ρ(T) (46:174).

## D. Labels
README.md:21: [Theorem] = complete proof in the book without outside check. `thm-subsequence-vacuum`: arguments for every step (stability 498-509; short time 521-529; sufficient condition 550-556; spectral persistence 564-572; free bounds 589-635; criterion 666-679; embeddings 685-698; selection 713-728), resting on [Theorem]s @thm-below-2pi, @thm-vacuum-energy. `thm-full-vacuum`: 771-780, 786-799, 803-847, 853-876, 889-897; majorant step at 799 is a single sentence ("the lattice nearest-neighbour bound supplies an integrable majorant at fixed l"). Both new [Theorem] labels set without independent pass; no PR exists for `codex/toda-lattice-lean`; when opened its description must list both. E:62 label matches (check-refs passes).

## E/G. Paths and audits
316 modules, 29 audit files, 1272 distinct audited names; no stray .lean outside MODULES except Audit files. 30 Lean identifiers in ch. 46–48 defined in a cited file and audited, except artifacts: `GasLimits` (def, SlabCoefficient.lean:61); `hamiltonian_of_orders` at 48:797 (file cited at 782, audited AuditUniqueness); `out/qsign/` at 49:255 (relative to code/sectors/, exists, predates these commits). Main theorems audited at AuditInterval.lean:101-107; `hamiltonian_subsequence` at AuditCommon.lean:82. Ch. 45, 49, 50, App. E cite no Lean files.

## Not checked
Mathematics (items 1–6); Lean definitions beyond statement level; build/axiom output; prior art (7b); rendering; whether the figure passes its own checks after the proposed edit; "among eigenvalues" ⇔ "in the spectrum".
