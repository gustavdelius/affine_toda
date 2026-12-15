# Claude handover · Part IX Lean proofs and book review

Prepared by Codex on 15 December 2026 for Gustav Delius. The proof and book snapshot to review is `3c8b285720b8f010c51e4bd8f4bd2f5088fc65ae` on `codex/toda-lattice-lean`. The handover itself comes later.

## Start here

Claude, please check whether the mathematical argument is sound, whether the Lean statements prove the claims as printed, and whether the rest of the book describes their scope consistently. **The new full-sequence theorem is awaiting independent review.** Give Gustav a verdict before continuing the research. Do not spawn subagents.

Use the existing Part IX worktree. Leave the main checkout, its preview, and the separate earlier-parts Tau Ceti project alone. Read `AGENTS.md`, the status labels in `README.md` and `sec-conventions` in `01-introduction.qmd`. Gustav authorised Codex to edit the book and publish this branch. He decides what is merged.

```bash
ROOT=/home/gustav/.codex/worktrees/toda-lattice-lean/affine_toda
cd "$ROOT"
REV=3c8b285720b8f010c51e4bd8f4bd2f5088fc65ae
git status -sb
git log -1 --oneline
git diff --stat 7d3a883 "$REV" -- part9-foundations appendices lean/toda_lattice code
git diff 7d3a883 "$REV" -- part9-foundations appendices/E-original-results.qmd
```

The diff isolates the last five proof commits. For the wider Part IX changes use `git diff fc73246fa824e42dce4abd6e230db8b2e4662b32 "$REV" -- part9-foundations appendices lean/toda_lattice code` (the merge base with `origin/main` at handover). `7d3a883` is a convenient baseline, without any presumption of prior review. If HEAD has moved, record the differences and use `git show "$REV:path/to/file"` for the frozen text. The launcher snapshots working files, including uncommitted changes. Check the tree before attributing a run to this commit.

During review, leave existing files and the Git index unchanged. Do not run figure scripts or render in this checkout. Use `referee_scratch/toda_ix_claude/` for original calculations and write the review to `briefs/toda_ix_claude_report.md`. Coordinate any subsequent edits with Gustav and anyone reviewing the same files.

## What is being claimed

Read [the continuum chapter](../part9-foundations/48-continuum-window.qmd) from “Free evolution in occupation coordinates” through `thm-full-vacuum`. Before reading the proof notes, write down the hypotheses and conclusions you infer from the chapter. Compare them with [FullHamiltonian.lean](../lean/toda_lattice/FullHamiltonian.lean), particularly `Toda.Cylinder.Sine.Schedule.full_hamiltonian` and `same_evolution`. Then consult the [analytical derivation](../lean/toda_lattice/SlabLimit.md), [module guide](../lean/toda_lattice/README.md) and [chronological checkpoint](toda_lean_checkpoint.md). Earlier checkpoint entries describe intermediate gaps, some since closed. Use current filenames and Quarto IDs over historical chapter numbers.

* Finite real charge family $q_j=\beta\alpha_j$, $\lVert\alpha_j\rVert^2\le 2$, $\beta^2<2\pi$, activities $z w_j$ with $z,w_j>0$. The comparison uses $\lVert q_j\rVert^2<4\pi$. Check `background` in `ReflectedLimit.lean` and the actual activity and Wick factors.
* Spatial Dirichlet interval of fixed length $L>0$ and fixed Wick reference circumference one. In Lean $N=T+1$, $M=W+2$, $a=1/N$, $Ma=L$. The hypothesis is a refining `Schedule L` with these exact equalities. Such square grids force $L=M/N$ rational. Check the construction for positive rational lengths in `SubsequenceToda.lean`. Flag any suggestion that an irrational length is covered by an existence construction.
* The normalized embedded powers on the common occupation space converge in operator norm at positive limiting times and strongly at zero. The semigroup is compact for positive times. Its generator with the convention $U(t)=e^{-tH}$ is closed, densely defined and Krein self-adjoint for field reversal. There is a real eigenvalue $E_0$ minimal in real part **among eigenvalues**, with a unit eigenvector and convergence of the normalized lattice energies. `same_evolution` compares grid limits at $t\ge0$ for the same data and length.
* The wider Euclidean result has different hypotheses. Read `Existence.lean`, `TodaWindow.lean` and `Threshold.lean` before interpreting the collapse window. The Hamiltonian conclusion above does not establish simplicity of the vacuum, identification of periodic continuum correlations with interacting thermal traces, the larger coupling window or infinite volume.

For earlier milestones, follow `briefs/toda_lean_checkpoint.md` from the top. Start with `Cylinder.lean` and `TodaLattice.lean` for lattice existence and positivity, `MilestoneII.md` for Newton and nearest neighbours, then the sections of the module guide on the ultraviolet threshold, transfer operator, reflection and reflected correlations. Record which of these dependencies you independently checked. The priority here is the chain leading to the full-sequence result.

## Review questions and proof map

All Lean filenames below are relative to `lean/toda_lattice/`. Give each item an independent derivation or computation. A successful build checks formal inference. The definitions, physical interpretation and printed proof still require scrutiny.

1. **Statement and normalization.** Trace `Schedule.rows` in `FreeContinuity.lean` through `RefiningRows.lean`, `NormGas.lean`, `StableSteps.lean` and `RadiusBounds.lean`. Recover the scalar multiplying a row from the Wick activity sum and free trace. Check that the energy is $-N\log(\mathrm{scaledRadius})$ and the same reference is used for every elapsed time. Compare `PositiveTimes`, `GridLimit`, `Evolution`, `dualPair` and the graph in `Hamiltonian.lean` with the book. Check whether the graph equality really gives the claimed adjoint domain. Keep the direct lattice vacuum proof in `TodaTransfer.lean` separate from the Tau Ceti trace argument in `CyclicTrace.lean`.
2. **Free modes and subsequences.** Commits `4c7b0e9` and `6b68818` lead to `thm-subsequence-vacuum`. Check the common embeddings and parity, continuity at zero, compactness, selection at countably many times and the upgrade to operator norm. Inspect `CommonRows.lean`, `FreeSmoothing.lean`, `TimeClusters.lean`, `TimeLimit.lean` and `SubsequenceToda.lean`. Check the totality and exact free normalization added in `0f070d9` against `FullModes.lean`, `ExactHeat.lean` and `FreeEvolution.lean`.
3. **Uniqueness test.** In `DiscOrders.lean`, `ActivityTests.lean`, `TestSelection.lean` and `OrderHamiltonian.lean`, derive why the physical activity is evaluated at $1/2$, why the coefficient contains $2^{-l}/l!$, and why the uniform Taylor bound suffices at short reciprocal times. Check quantifier order in mesh, time, order and finite endpoint support. Follow the use of totality and the semigroup law to all nonnegative times.
4. **Covariance comparison.** For `c866932`, independently invert a small cylinder Laplacian, including the seam for $N=1,2$ where the two time neighbours coincide. Compare with `SpatialGreen.lean`, `ShiftCov.lean` and `ImageIdentity.lean`. With $r=e^{-\omega}$ and $\kappa=r^{-1}-r$, verify that subtracting the open contraction gives numerator $r^{N-h}+r^{N+h}$ over $1-r^N$ in each mode with its common $1/\kappa$ factor. Check the summable bound for $ah\le1/2$, the zero extension of missing modes and the diagonal limit in `DeltaLimit.lean`. Recompute the Wick cancellation in `ImageWick.lean` for two distinct particles sharing a site.
5. **Regrouping.** For `3c8b285`, enumerate the ordered choices for one and two steps at orders one and two. Include repeated choices on a half row. Compare the coherent shift recursion with `SlabChange.lean`, `OrderedSum.lean`, `WickDensity.lean` and `IntervalSum.lean`. Check the opposite bra and ket signs, endpoint multiplicities $1,2,\ldots,2,1$, $a^{2l}$, the factorial and the species sum. The periodic pair sum excludes equal particle indices. The image correction includes its diagonal.
6. **Limit and closure.** Verify domination in `RatioBound.lean` even when a species weight vanishes. Its constant may depend on $l$. Check the null time slices, use of representatives near the seam, spatial walls and collisions in `IntervalSites.lean`, `SiteGaps.lean` and `IntervalPoint.lean`. Follow `all_densities` and `all_positive` in `DensityLimit.lean` back to `SlabCriterion.lean`. Confirm that no unproved convergence premise survives in `full_hamiltonian`. Check the even and odd restrictions in `Interleave.lean`.
7. **Book integration.** Compare the H4/H5 rows and opening summary of `45-twelve-gaps.qmd`, the H1–H5 paragraph in `48-continuum-window.qmd`, the C2/C3 and vacuum statements in `50-unitarity.qmd`, and the Part IX entry in Appendix E. All three chapters are in `part9-foundations/`. Check `thm-subsequence-vacuum` and `thm-full-vacuum` separately for their **[Theorem]** labels. Trace upstream conventions in `46-lattice.qmd` and `47-continuum-thresholds.qmd`. Check claims of originality and source attribution against the cited publications and prior work, including Delius’s. Quote the supporting source lines with locations. Mark inaccessible sources unclear. No published-paper correction was introduced in these five commits.

## Reproduce on Viking

**Run all Lean and Lake work on Viking.** The local machine previously ran out of memory. Read `/home/gustav/Git/affine_toda/referee_scratch/viking/HANDOFF.md`. Use Gustav’s existing SSH master and the Slurm launcher, leave the connection open and keep builds off login nodes. If disconnected, follow the handoff’s reconnection instructions. Check any pending job before resubmitting.

```bash
V=/home/gustav/Git/affine_toda/referee_scratch/viking
P="$ROOT/lean/toda_lattice"
cd "$P"
# Focused check of the last stage
"$V/run" "$P" +FullHamiltonian AuditInterval.lean
# Full Part IX library and every recorded audit
audits=(Audit*.lean)
printf '%s\n' "${#audits[@]}"
"$V/run" "$P" TodaLattice "${audits[@]}"
```

Use Bash in the same shell as the initial commands. The above targets Part IX. The other project’s `--verify-436` runs a different verifier. The pinned versions are Lean 4.36.0, Mathlib `fc4f59e577fe` and Tau Ceti `d91980bdc255`. The historical full run was Viking job `39534620` on a staged project snapshot, about 98 seconds on-node excluding queue time. Its output was compared with the branch sources and saved reports. The focused run was `39534617`. The authoritative deliverable is the committed tree. Recheck it directly.

For a fresh job replace the example number below. Look for a completed build and exit code zero. Compare each printed declaration and axiom set with the corresponding file named by [the verifier](../code/check_toda_lean.py). At the reviewed commit expect **316 modules, 29 reports and 1,272 distinct audited theorem names**, including 84 in `AuditInterval.lean`. Check for omitted declarations as well as unexpected dependencies. Allowed axioms are `propext`, `Classical.choice` and `Quot.sound`. Reject placeholders, custom axioms and untrusted shortcuts. The launcher saves the full log in `$V/logs/`. The Python verifier also recompiles into a temporary directory and compares records. Distinguish those procedures in the report.

```bash
job=39534620
"$V/viking" status "$job"
grep -E '^(State:|Checking |error:|Build completed)' "$V/logs/$job.log"
cd "$ROOT"
python3 check-refs.py
```

At handover the reference checks passed with the existing warning at `citation.qmd:11` about `@sec-about`. They do not check mathematical equivalence or rendered layout. No new render was run in the final pass.

## Deliverable and next work

Record the date, model, reviewed SHA, actual snapshot and job IDs in the report. Give a verdict of **correct**, **wrong** or **unclear** per item with evidence, file and line, proposed replacement text for errors, and a recommendation for each theorem label. List unchecked claims explicitly. Distinguish flaws in the proof, formal statement, exposition and build. For an example of report depth see `briefs/referee_defects_38_40_report.md`.

If Gustav asks you to integrate findings, rederive them before editing. Record acceptances, modifications and rejections in an Integration section. Keep the chapter, status tables, Appendix E, Lean guide, audit records and verifier consistent. Run `python3 check-refs.py` before any book commit and use the repository’s scratch render procedure for layout review when resources permit. Leave publishing and merging to Gustav’s instructions.

After review, the next analytical question is how to justify passing from the finite lattice trace formula to continuum interacting correlations. Operator-norm convergence alone cannot justify taking traces in infinite dimension. Start by specifying the required trace or insertion estimates and checking which lattice bounds are uniform. Keep this research separate from the verdict on the current Hamiltonian theorem.
