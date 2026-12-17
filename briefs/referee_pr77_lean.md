# Independent review of PR #77 · What do the Lean theorems prove?

You are an independent mathematical-physics referee familiar with Lean 4. Give the editor a decision on **each assertion of formal coverage** in [PR #77](https://github.com/gustavdelius/affine_toda/pull/77). Could a reader deduce the promised result from the cited declarations under the assumptions printed in the book? Where the answer is no, state the strongest justified wording. A correct Lean theorem can be cited incorrectly. A correct book theorem can still lack a formal proof.

This is a single directed comparison across Parts I–IX. Work from the repository root of `codex/toda-lean-book-integration` at **`372b31f47a69dba9dc0bf58bd1efc84853d0c890`**, based on `fc73246fa824e42dce4abd6e230db8b2e4662b32`. The editor's checkout is `/home/gustav/.codex/worktrees/lean-book/affine_toda`. The runner supplies a copy without Git metadata in `~/referee-copy/referee_pr77_lean-codex/`. In that copy use the specified revision and record that the SHA was supplied. With Git, verify the reviewed files against that SHA and describe any drift. Read the final text, including unchanged definitions and hypotheses. The diff alone omits some of them.

## Rules

- Other agents may be editing files in this worktree at the same time.
- Do not edit any existing file, and do not run figure scripts in a shared worktree (they overwrite tracked SVGs in place).
- Do not run git commands that change the index or the working tree (no commit, checkout, stash, reset, rebase or restore).
- Do not run `quarto render`.
- Do not spawn subagents.
- Write scratch scripts only under `referee_scratch/pr77_lean/`.
- Write the report to `briefs/referee_pr77_lean_report.md`.

Do not post to GitHub. Record proposed fixes in the report. The editor decides what to change.

## Independent comparison

Read `AGENTS.md`, the Status section of `README.md`, `01-introduction.qmd` at line 29 and `sec-conventions`, and Appendix C at `sec-affine-lean` and `sec-lattice-lean`. For each row below read the complete statement and its surrounding definitions **before** the Lean account. Find IDs with `grep -rn '{#<id>}' part*/ appendices/ outlook/ *.qmd`. Use the sources in `lean/affine_toda/`, `lean/toda_lattice/` and `lean/CyclicVolume.lean`.

First write your own translations, without relying on `lean/affine_toda/BOOK.md`, project guides, `briefs/toda_ix_lean_statement_check.md` or `briefs/toda_ix_claude_report.md`. Consult those afterwards for disagreements and omissions. Keep your initial reasoning. Earlier verdicts carry no evidential weight.

1. **Fix the target.** Give the ID or file and line, printed status and a short quotation. Split conjunctions, numbered parts, examples and special cases. Record ambient conventions, quantifier order, admissible parameters, domains, limits and claimed uniformity. Treat “Complete for” as a claim about exactly the named formula or class. For “Complete” include every mathematical clause of the statement. Distinguish the book's evidence label, such as [Numerical], from the scope of a formal proof.
2. **Read the formal statement.** Locate every relevant declaration by qualified name and source line. Expand definitions, structures, typeclasses, namespace variables and implicit parameters until the mathematical content is clear. Translate them into the book's notation. Check that definitions encode the intended objects, that the hypotheses can hold for the advertised examples and that no premise already supplies the substantive conclusion. Trace any cited chain of lemmas to the actual specialization.
3. **Prove the implication.** Write the instantiation and derive *each Lean premise from the printed assumptions*. Then derive *each promised conclusion from the Lean result*. Identify the source of each step. A stronger Lean theorem is fine. Literal equivalence in both directions is unnecessary. A nontrivial missing lemma proved only on paper must be identified even if you can supply it. Distinguish definitional translation, additional informal reasoning and an unresolved gap.
4. **Try to separate the statements.** Test singular and boundary cases, vacuous antecedents and changes in quantifier order. Give an admissible counterexample where possible. An extra premise alone does not refute the book theorem. Identify which implication fails. For “Partial”, test the exact positive claim and the stated limitation. For “None”, search the project for an overlooked equivalent theorem or combination, and give the search scope.
5. **Supply independent evidence for every verdict.** Give a written derivation, a small independently formulated Lean implication with explicit instantiations, or your own calculation with inputs and output. A numerical example can refute a universal statement but cannot establish it. A name match, a successful build, an axiom list or an earlier proof summary alone earns **unclear**. For the expected evidence depth see `briefs/referee_defects_38_40_report.md`.

## Inventory at the reviewed revision

Each number is a source line in the linked chapter. Give every listed note its own report row keyed by chapter and line. The columns reproduce the book's wording, without endorsing it. Also inspect the prose listed below the table. Split rows as needed when different clauses deserve different verdicts.

| Chapter | Complete | Complete for … | Partial | None |
|---|---|---|---|---|
| [02-integrable-qft](../part1-background/02-integrable-qft.qmd) | — | 187 | — | — |
| [04-non-hermitian](../part1-background/04-non-hermitian.qmd) | 44 | — | — | — |
| [06-affine-algebras](../part2-algebra/06-affine-algebras.qmd) | — | 49 | 99 | — |
| [07-quantum-groups](../part2-algebra/07-quantum-groups.qmd) | — | 172 | — | — |
| [09-lagrangian](../part3-classical/09-lagrangian.qmd) | — | 49, 124 | — | — |
| [10-solitons](../part3-classical/10-solitons.qmd) | — | 61, 124 | — | — |
| [11-reality](../part3-classical/11-reality.qmd) | 51, 63 | — | — | — |
| [12-perturbation-theory](../part4-real-coupling/12-perturbation-theory.qmd) | — | 29 | — | — |
| [13-simply-laced](../part4-real-coupling/13-simply-laced.qmd) | — | 49 | — | — |
| [14-non-simply-laced](../part4-real-coupling/14-non-simply-laced.qmd) | — | — | 47 | — |
| [16-superalgebra-toda](../part4-real-coupling/16-superalgebra-toda.qmd) | — | — | 161 | — |
| [18-thimbles](../part5-semiclassics/18-thimbles.qmd) | — | — | 126 | — |
| [19-jordan-chains](../part5-semiclassics/19-jordan-chains.qmd) | — | 273 | 65, 103, 162, 231, 306, 354 | — |
| [22-construction](../part6-soliton-smatrices/22-construction.qmd) | — | — | 116 | — |
| [28-rsos](../part6-soliton-smatrices/28-rsos.qmd) | — | — | 69 | — |
| [29-boundary-scattering](../part7-half-line/29-boundary-scattering.qmd) | 255 | — | — | — |
| [33-boundary-quantum-groups](../part7-half-line/33-boundary-quantum-groups.qmd) | — | — | 82, 113, 162 | — |
| [34-soliton-reflection](../part7-half-line/34-soliton-reflection.qmd) | — | — | 68 | — |
| [35-quantum-symmetric-pairs](../part7-half-line/35-quantum-symmetric-pairs.qmd) | 123 | — | 169 | — |
| [36-particle-reflection](../part7-half-line/36-particle-reflection.qmd) | — | — | 37 | — |
| [37-defect-scattering](../part8-defects/37-defect-scattering.qmd) | — | 299 | — | — |
| [38-defect-sine-gordon](../part8-defects/38-defect-sine-gordon.qmd) | 316 | — | — | — |
| [39-defect-conditions](../part8-defects/39-defect-conditions.qmd) | — | — | 69, 329 | — |
| [40-defect-solitons](../part8-defects/40-defect-solitons.qmd) | — | — | 51 | — |
| [41-defect-quantum-groups](../part8-defects/41-defect-quantum-groups.qmd) | 106 | — | — | — |
| [42-soliton-transmission](../part8-defects/42-soliton-transmission.qmd) | — | — | 152 | — |
| [43-defects-and-boundaries](../part8-defects/43-defects-and-boundaries.qmd) | — | — | 151 | — |
| [46-lattice](../part9-foundations/46-lattice.qmd) | 47, 69 | — | 124, 186 | — |
| [47-continuum-thresholds](../part9-foundations/47-continuum-thresholds.qmd) | 100, 229, 243, 265, 298, 344 | — | — | 201 |
| [48-continuum-window](../part9-foundations/48-continuum-window.qmd) | 56, 158, 183, 231, 309, 419, 731, 910 | — | 334 | 24, 441 |

There are 41 notes in Parts I–VIII and 22 in Part IX. Reconcile your count with the source. In particular, the 115 theorem citations in Parts I–VIII include six in the separate scope paragraph at 19, line 164. The 26 citations in the 22 Part IX notes exclude additional references embedded in the proofs. Count repeated uses against each distinct printed claim.

Check these additional passages for assertions about Lean or what a script verifies. A single sentence can add a stronger claim or supply a missing qualification.

- Chapter 19, line 164.
- Chapter 45, line 78.
- Chapter 46, lines 12, 90, 147, 161, 177, 225, 233.
- Chapter 47, lines 27, 37, 131, 157, 174, 186, 188, 253, 322, 333, 354.
- Chapter 48, lines 76, 167, 195, 219, 238, 283, 295, 320, 347, 428, 477, 493, 495, 503, 525, 529, 550, 577, 604, 656, 675, 700, 719, 752, 788, 803, 818, 820, 871, 900, 924.
- Introduction line 29, Appendix C lines 17–27, Appendix E lines 15, 36, 46, 48, 52, 54 and 59–63, and the H3–H5 summary in chapter 45, lines 78–80. Follow their cross-references and compare the Outlook. Search for further claims in prose, including unqualified theorem names.

## Comparisons requiring particular care

Work in this order, then close every remaining row. These are questions for independent verification. For each, say whether the formal coverage wording and the separate printed label are justified on the evidence examined. Leave any unexamined printed proof explicitly unassessed.

1. **Hamiltonian and vacuum, chapter 48.** For the new [Theorem] statements `thm-subsequence-vacuum` and `thm-full-vacuum`, unpack `Schedule`, `PositiveTimes`, `GridLimit`, `Evolution`, `dualPair` and `scaledRadius` in the dependencies of `SubsequenceToda.lean` and `FullHamiltonian.lean`. Translate unit Wick reference circumference, rational positive length, square meshes, charge bounds, positive activities and $\beta^2<2\pi$ into the formal data. Reconstruct the embedding and time scaling. Separate subsequence existence, convergence on the full sequence and equality for two schedules on one common space. Check the topology at positive times and zero, compactness, the generator sign, equality with the Krein adjoint including domains, the logarithmic normalization and the comparison of the real vacuum energy with all eigenvalues. Which conclusions, if any, extend to correlations, uniqueness of a vacuum vector or infinite volume?
2. **Cyclic spectrum, chapter 19.** For both [Theorem] parts of `prp-an-zeros`, check all ranks and species, including the translation mode, coincident energies, the threshold resonance and the $a_4^{(1)}$ cancellation. Starting with `Toda.Net.isolated_net_count`, determine exactly what `isolated`, `roots`, `multiplicity` and the spectral variable mean. Does an equality at an already isolated eigenvalue also exclude a spurious net zero elsewhere? Supply the additional implication if needed. Trace the physical sum-zero restriction, weak $H^2$ domain, generalized eigenspace, sheet and branch choices. Check each direction claimed for `thm-jordan-chains`, `lem-wronskian`, `thm-hirota-factorization` and `prp-hirota-form`. For `prp-cn-threshold-blocks`, recompute the change from $\partial_\kappa$ to $\partial_\lambda$ and the large-$x$ coefficient including the shift $\xi$.
3. **Determinant and heat trace, chapter 19.** Break `prp-net-count` into the opening determinant assertion and each numbered conclusion. Translate $Q=V_2R_0V_1$ and $R_0=(\mathcal A_0-\lambda)^{-1}$ into `Toda.ProdDet.chapter_product`, `Toda.Mult.chapter_count` and `Toda.Fred.net_theorem`. For each line identify which trace-ideal estimates, local or global factorizations and restrictions on rational factors are assumed and which are derived. Check the eigenvalue product with algebraic multiplicities, analytic domain, order at cancellations, sign of the relative trace and the passage to real-root channels. Keep the general conditional result, compact-support comparison and explicit cyclic specialization separate.
4. **Finite volume, chapters 46–48 and Appendix C.** Compare the Gaussian transfer space with the one in `thm-krein-transfer` and `thm-vacuum-energy`. Identify the exact measure, kernel, normalization and any unitary identification needed. Test the use of `Toda.Cluster.finite_volume_existence` for both `prp-continuum-limit` and `thm-window`. Check the multiset threshold against each affine family, strict inequalities and equality at collapse, root lengths, external charges, insertion cells, dependence of constants on $p$, and all meshes versus eventually fine meshes. Separate coefficient limits, summability, normalized correlations and divergence. Independently specialize `thm-below-2pi` via `lean/CyclicVolume.lean`. Verify the physical isometry, marks, rank-one case and every conclusion retained by the specialization.
5. **Unqualified completeness in Parts I–VIII.** Check all seven entries in the “Complete” column for Parts I–VIII. In chapter 4 distinguish algebraic from geometric multiplicity and specify the form preserved. In chapter 11 derive the two integrals and test the parity argument for general reduced data. In `prp-ly-reflection` [Numerical] distinguish regular values from meromorphic identities, check the two specializations and the opposite sign. In chapters 35, 38 and 41 test the Serre obstruction for the stated parameters, decay and independence of localized modes including zero defect rapidity, and the passage from generic intertwiners to the triangle relation including infinite-dimensional defect space.
6. **Restricted and partial results.** Apply the same test to each remaining claim. For example, does a bilinear identity alone construct a nonsingular Toda field? Does a calculation in one representation imply the universal algebra relation? In chapter 33 check pointwise uniqueness at $y^4=1$ and the generic statement separately. In chapter 42 separate a fixed-rank matrix calculation from a sign choice for every rank. Check all “None” entries against the library, including results used later in the same chapter.
7. **Summaries, attribution and checks.** Compare every affected Appendix E item with its source. Flag any stronger novelty or priority claim inferred from formalization alone. Check the citation for each step delegated to the literature that is needed to close a claimed implication, and any changed attribution of originality. For the reflection sign consult hep-th/9306002 and hep-th/9712197, including the erratum where relevant, and compare Appendix D. For the Hamiltonian context see `trotter1958` and `jakobczyk1988` in `references.bib`. Give the exact source line and locator for each literature verdict. Texts may be in `papers/` or `~/referee-copy/papers/`. If unavailable, mark the citation unclear. Keep bibliographic issues distinct from the proof comparison.

## Conventions and checks

Use the root lengths and marks in the relevant chapter, especially for twisted algebras. Track $h=n+1$ in cyclic type, $x^\pm=t\pm x$ and the book's left half-line $x\le0$. For Parts VI–VIII check `eq-q-physical`, $q=e^{-4\pi^2 i/\beta^2}=-e^{-i\pi\omega}$, the opposite coproduct relative to chapter 7, tensor order and the permutation in $\check R$. Distinguish inversion of $q$ from its sign change. Read `briefs/part8_defects_conventions.md` and `briefs/superalgebra_toda_conventions.md` where applicable. For chapter 38 compare both linearizations and the range of defect rapidities in the tail matching. Keep spatial length, period and Wick reference scale distinct.

The two projects pin Lean 4.36.0, Mathlib and Tau Ceti. Inspect `lean/README.md`, both manifests and the checker sources. Verify what each script actually checks. The authors report 2,450 and 1,272 audited declarations respectively. The cyclic specialization is checked separately. Check for hidden hypotheses, placeholders and unexpected axioms affecting the cited results. The stated allowlist is `propext`, `Classical.choice`, `Quot.sound`.

The reference and citation checks (`python3 check-refs.py`, `python3 code/check_affine_lean.py --links-only`) take seconds. The two numerical scripts `code/check_orientation.py` and `code/check_well.py` cover ten and four cases in a few seconds. Full builds and audits via `code/check_affine_lean.py` and `code/check_toda_lean.py` take minutes with warm caches. A rebuild is optional. For Lean experiments use the editor's existing Viking setup if available, with scratch copies only. Otherwise give written derivations and identify any untested elaboration. A source-level comparison can proceed without a build.

## Report

- Give date, reviewer, model, revision, checks actually run and limitations. Lead with any wording that would mislead a reader, ranked by consequence.
- Supply the 63-row comparison, with subrows for mixed cases, and a separate list for additional prose and summaries. For each record the quotation, status, Lean location, instantiated assumptions, conclusion obtained, independent derivation or reference to a numbered calculation in your report, and any gap. Use **correct / wrong / unclear** for the coverage assertion. Separately state the supported scope, such as whole statement, named formula, conditional result or no proof located.
- For every error give the file and line, the smallest precise replacement text and any corresponding changes needed in summaries. Distinguish a wrong theorem, a missing formal step and an inaccurate citation. Do not recommend a status upgrade from a Lean check alone.
- Reconcile totals by part and verdict. List unchecked clauses and why, any disagreements with the earlier comparisons, and other observations marked unverified. If work is incomplete, preserve all outstanding rows as **unclear**. Give the editor a short list of changes needed before merging.
