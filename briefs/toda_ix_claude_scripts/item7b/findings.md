# item7b · Prior art and attribution — findings

Referee: Claude Opus 5.5 subagent, 15 December 2026 (not model-diverse). File writes were refused to the subagent; the coordinator saved its final report here. Evidence: reading, INSPIRE/arXiv/MSP retrieval (pdftotext in the subagent's scratchpad), derivations. No Lean, Viking or Python. Zotero storage held no relevant PDFs. Book files at 25c8eb8 identical to 3c8b285.

## Inventory

- `sec-time-limit` (48:460–902) cites nothing.
- ch. 48 Notes (48:916): only "cluster expansions [@benfatto1982]" and the "window results"; nothing on the Hamiltonian results.
- Appendix E line 62 lists both theorems as original for all β²<2π, ‖α_j‖²≤2 (includes sine-Gordon); unlike line 63 it lacks a "not yet checked independently" clause. (Coordinator verified.)
- All cited keys exist (`benfatto1982`, `junnila2020`, `lacoin2015`). `guillarmou2025`, `yao2026`, `nicolo1986` are in the bib but uncited in Part IX. No keys for Trotter, Jakóbczyk–Strocchi, Dimock–Hurd, Fröhlich–Seiler, Fröhlich–Park.

| # | Claim / location | Verdict | Class | Severity |
|---|---|---|---|---|
| F1 | 48:916 Notes silent on prior art of `sec-time-limit` | wrong by omission | exposition | moderate |
| F2 | E:62 originality claim includes sine-Gordon | unclear, likely overclaim for a_1^(1) | exposition | minor–moderate |
| F3 | 47:356 credits Benfatto–Gallavotti–Nicolò with sine-Gordon "below the first threshold" | wrong | exposition | minor |
| F4 | 48:438 (also 47:9, 47:225) "whole ultraviolet window" for sine-Gordon | correct, could mislead | exposition | minor, optional |
| F5 | 48:28 imaginary chaos constructed for \|q\|²<4π | correct | – | – |
| F6 | ch. 45 / ch. 50 statements of `thm-full-vacuum` | correct, no overclaim | – | – |
| F7 | prior art in Delius's own papers | none found | – | – |
| F8 | earlier Hamiltonian/vacuum for complex affine Toda on a Dirichlet interval | none found (not exhaustive) | – | – |

## F1. Missing prior art for `sec-time-limit`

- Guillarmou–Kupiainen–Rhodes (arXiv:2310.18226, `guillarmou2025`): §1.1 "its Hamiltonian ... is non self-adjoint"; Remark 1 p. 10: generator of the semigroup of annuli "is not self-adjoint but it has discrete spectrum and non-trivial Jordan blocks", "studied in a forthcoming work"; §5.3, §6 "under the constraint β² < 2" = book's |q|²<4π (F5).
- Yao (arXiv:2605.25494, `yao2026`): higher-rank finite Toda with Segal gluing; §1.3 leaves "Hamiltonian spectrum" to future work.
- Both conformal, compactified field, closed surfaces, no mass, no Dirichlet walls, no vacuum theorem: they do not anticipate `thm-full-vacuum`, but the Notes should relate to them (currently cited only at 51:17).
- Trotter, Pacific J. Math. 8 (1958) 887: approximating Banach spaces with maps P_n (§2); Thm 5.3 assumes "‖T_n^k‖ ≤ M e^{Kkh_n}" and gives T(t) = lim T_n^{[t/h_n]}. Same framework as the book's stability bound ‖V_a^m‖ ≤ e^{Cma} and embeddings e_i, p_i; the book's route (compactness + matrix elements) differs, but the debt should be stated. Optional: Kato IV §3 (spectral upper semicontinuity), Mehler.
- Indefinite-metric reconstruction: Jakóbczyk–Strocchi, CMP 119 (1988) 529, "Modified euclidean axioms for local QFT's without positivity"; Loeffelholz–Morchio–Strocchi, math-ph/0212037, "a generalization of the Osterwalder-Schrader reconstruction", "unique Krein structure". The book's "no common Hilbert topology" is the known Hilbert-majorant issue.
- Proposed replacement for 48:916 (needs keys `trotter1958`, `jakobczyk1988`):
  > The cluster expansions used here are in the tradition of constructive field theory for Coulomb gases [@benfatto1982]. The window results are new here and have not yet been independently refereed (open problem 1 of @sec-open-problems). The approximation of a semigroup by powers of operators on approximating spaces under a uniform stability bound goes back to Trotter [-@trotter1958]; @sec-time-limit uses compactness instead of convergence of generators. Euclidean reconstruction without positivity, giving indefinite-metric representations, is due to Jakóbczyk and Strocchi [-@jakobczyk1988]. Guillarmou, Kupiainen and Rhodes [-@guillarmou2025] construct compactified imaginary Liouville CFT for $|q|^2<4\pi$ in our normalization; its Hamiltonian, the generator of the semigroup of annuli, is not self-adjoint. Yao [-@yao2026] extends the construction to Toda CFT. The Hamiltonian, Krein self-adjointness and real vacuum energy of @thm-subsequence-vacuum and @thm-full-vacuum, for the massive theory on a Dirichlet interval, are new here; for sine-Gordon, whose potential is real, the finite-volume theory in this range is classical constructive field theory.

## F2. Sine-Gordon inside the originality claim

For a_1^(1), β²<2π is β_SG²<4π (47:32), the classical Wick-ordered range, with Hermitian potential 2cos βφ. Classical constructions: Fröhlich 1976 (CMP 47, Erice lectures); Fröhlich–Seiler 1976 (Helv. Phys. Acta 49, 889), described by Bahns–Fredenhagen–Rejzner as Euclidean work needing "an extra mass term, or alternatively, a spatial cutoff"; Fröhlich–Park 1977 (HPA 50, 315); Bahns–Fredenhagen–Rejzner 2021 (CMP 383, 1); Bauerschmidt–Webb §1.3 "Haag–Kastler nets of the sine-Gordon model with finite volume interaction". Erice and HPA texts inaccessible: a Hamiltonian on a Dirichlet interval specifically is unverified.

Proposed replacement for E:62:
> - **[Theorem]** For $\beta^2<2\pi$ and $\lVert\alpha_j\rVert^2\le2$, every refining sequence of square meshes at fixed spatial length and unit Wick reference circumference gives the same compact evolution at positive times for the same charges and activities, a Krein self-adjoint Hamiltonian and a real vacuum energy minimal in real part among eigenvalues. For non-Hermitian potentials (rank at least two) this is new; for sine-Gordon the finite-volume theory in this range is classical. The proof has not yet been checked independently (@thm-subsequence-vacuum, @thm-full-vacuum).

## F3. Benfatto–Gallavotti–Nicolò treat the range above the first threshold

Their abstract treats "the region 4π<α²<ᾱ²" with 6π<ᾱ²<8π; title "On the massive sine-Gordon equation in the first few regions of collapse" (coordinator verified from references.bib). Part I has it right (03:182). Replacement for 47:356:
> The continuum limit of the two-component Coulomb gas, that is of sine-Gordon below the first threshold, is due to Fröhlich [-@frohlich1976]; Benfatto, Gallavotti and Nicolò [-@benfatto1982] and Nicolò, Renn and Steinmann [-@nicolo1986] treat the regions of collapse above it with counterterms.

## F4. "Whole ultraviolet window" for sine-Gordon

True under the book's definition, but sine-Gordon is constructed with counterterms up to β_SG²<8π (Dimock–Hurd, CMP 156 (1993): "finite volume for 0<β<8π"; Nicolò–Renn–Steinmann 1986). Optional addition: "(with further counterterms the Euclidean sine-Gordon theory is known up to $\beta^2<4\pi$ [@nicolo1986])."

## F5. Chaos range derivation

C ≃ −(1/2π) ln r (47:351), so e^{iq·φ} = e^{iγX} with E[XX] = ln(1/r), γ² = |q|²/2π. Imaginary chaos needs γ²<2, i.e. |q|²<4π, i.e. β²<2π for a long root. GKR §5.3: convergence for β²<2, attributed to Lacoin–Rhodes–Vargas Thm 3.1. Junnila–Saksman–Webb abstract gives no explicit range.

## F6–F8

- F6: 45:65, 79–80; 50:89, 109, 124–125, 133 correctly scoped, no novelty claim.
- F7: arXiv author "Delius", 41 papers: S-matrices, quantum groups, boundaries, soliton masses (hep-th/9411176), boundary mechanics (hep-th/0106275); none on Coulomb gas, lattice regularization, Krein space or constructive Hamiltonians.
- F8: nothing found for imaginary-coupling affine Toda / non-Hermitian multi-species gas with Dirichlet walls. Nearest: GKR, Yao. Distler–Elshimy (arXiv:2609.22717) finite A_n Toda correlators, no Hamiltonian in abstract. Albeverio–Høegh-Krohn trigonometric interactions real-symmetric (abstracts).

## Not checked

Full texts of Fröhlich Erice lectures, Fröhlich–Seiler, Fröhlich–Park, Albeverio–Høegh-Krohn, Hofmann, Yngvason; whether GKR's announced spectral paper has appeared; the mathematics and Lean of `sec-time-limit`; the "new here" claim for lattice Krein results in ch. 46 Notes; 45:101 novelty claim; Delius papers not on arXiv. Search not exhaustive.
