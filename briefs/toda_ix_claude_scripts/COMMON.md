# Common instructions for the Part IX independent review (Claude referee team)

You are one member of a referee team reviewing Codex's Lean formalisation and book text for
Part IX of a Quarto book on affine Toda field theory. The editor is Gustav Delius.
The coordinating session assembles the final report from your findings. Be sceptical: Codex wrote
both the proofs and the handover, and nothing in either is to be trusted without your own check.

## Where things are

- Worktree (your working directory, absolute):
  `/home/gustav/Git/affine_toda/.claude/worktrees/pr32-paper-lean-review-13bc09`
  HEAD is `25c8eb8`; the snapshot under review is `3c8b285` (the only difference is the handover
  brief in `briefs/`). Do NOT cd to `/home/gustav/Git/affine_toda` or to the Codex worktree.
- Handover brief with the proof map: `briefs/toda_ix_claude_handover.md` (read the section for your item).
- Book chapters: `part9-foundations/45-twelve-gaps.qmd` … `50-unitarity.qmd`; the main text is
  `part9-foundations/48-continuum-window.qmd`, section `sec-time-limit` (line 460 on), ending with
  `thm-subsequence-vacuum` (line 704) and `thm-full-vacuum` (line 882).
- Lean project: `lean/toda_lattice/` (316 modules, flat directory, long lines). Module guide
  `lean/toda_lattice/README.md`, analytical derivation `lean/toda_lattice/SlabLimit.md`,
  chronological checkpoint `briefs/toda_lean_checkpoint.md`. Top theorem:
  `Toda.Cylinder.Sine.Schedule.full_hamiltonian` and `same_evolution` in `FullHamiltonian.lean`.
- Repository rules: `AGENTS.md` (read "Rule 1", "Conventions and known traps" and "Refereeing").
  Status-label meanings: `README.md`. Conventions: `01-introduction.qmd`, `sec-conventions`.
- Useful diffs: `git diff 7d3a883 3c8b285 -- part9-foundations appendices lean/toda_lattice code`
  (last five proof commits) and `git diff fc73246 3c8b285 -- ...` (all of the Part IX work).

## Hard rules

1. Edit NO existing file. Run no git command that changes the index or working tree
   (no commit, checkout, stash, reset, restore, add). Read-only git (`log`, `show`, `diff`, `grep`) is fine.
2. Write only under your own scratch directory `referee_scratch/toda_ix_claude/<your-tag>/`
   (the tag is given in your prompt). Put your scripts there and your findings in
   `referee_scratch/toda_ix_claude/<your-tag>/findings.md`.
3. Never run `lean`, `lake` or `elan` on this machine (it ran out of memory before). Never run
   `quarto render`, figure scripts, or `code/check_toda_lean.py`.
4. Lean calculations go to the Viking cluster only, and only if a question truly needs Lean
   elaboration (for example a non-vacuity instantiation, `#print axioms`, `#check` of an unfolded
   statement, or a small sanity lemma). Reading the Lean source answers most questions. Procedure:
   - copy the project: `cp -r lean/toda_lattice referee_scratch/toda_ix_claude/<your-tag>/proj`
     (remove any `.lake` inside the copy), add `Probe<Something>.lean` to the copy;
   - `V=/home/gustav/Git/affine_toda/referee_scratch/viking; "$V/run" "$PWD/referee_scratch/toda_ix_claude/<your-tag>/proj" --check ProbeSomething.lean`
     (use a 10-minute Bash timeout; it prints a Slurm job id, waits and saves `$V/logs/<job>.log`).
     If the wait times out, do not resubmit: use `"$V/viking" status <job>` / `"$V/viking" wait <job>`.
   - Jobs queue behind each other (shared cache) and a full build by the coordinator is in flight,
     so batch your probes into at most one or two jobs. Record every job id in your findings.
   - Never touch the SSH master connection, never ask for credentials.
5. Python (numpy, sympy, mpmath, scipy are installed) is the tool for independent computations.
   Write each script from the definitions in the book/Lean statements, not by copying the book's
   own scripts. Each check prints one `PASS` or `FAIL` line. Avoid roots of unity and other
   special values; use generic parameters (e.g. L = sqrt(2) where the argument allows irrational L,
   otherwise rational L such as 3/2, 2/3). Use `python3 -u` when redirecting output.
   Never use `pgrep -f`/`pkill -f`.
6. Do not spawn subagents. Do not edit the book, the Lean files or the briefs.

## Evidence standard (from AGENTS.md "Refereeing")

- For every item give one independent computation: a derivation written out, or a script of your own
  with its output. A successful Lean build is evidence of formal inference only; the definitions,
  the hypotheses, the match between the Lean statement and the printed claim, and the printed
  proof all need separate scrutiny. A verdict without its own evidence counts as "unclear".
- When judging a Lean statement, unfold every definition it mentions down to Mathlib and ask:
  could this be vacuous, trivially true, or a different statement from the book's? Look for
  hypotheses that cannot be satisfied, definitions by `Classical.choose`/`if … then … else 0`
  that make a conclusion trivial, junk values (division by zero, `Real.log` of non-positive,
  `Real.sqrt` of negative), wrong quantifier order, and structure fields that smuggle in
  assumptions. Quote the Lean text with file and line.
- When judging the book text, check each sentence of the relevant passage: is it true, does the
  proof given actually prove it, does it match what Lean proves (hypotheses AND conclusion), is
  every symbol defined, are scripts/files cited correctly.
- Literature claims: quote the exact source line with location, or mark "unclear/inaccessible".
- Verdict per item: **correct**, **wrong** or **unclear**, with evidence, file and line, and for
  errors a proposed replacement text. Classify each flaw as one of: proof (mathematics),
  formal statement (Lean), exposition (book), build. Rank flaws by severity.
  Also list explicitly what you did NOT check.

## What to return

Write `findings.md` in your scratch directory (complete, self-contained, with file:line references,
script names and outputs). Your final message to the coordinator is a summary of at most ~60 lines:
the verdict table, every flaw with location and severity, proposed replacement texts for errors,
and the list of unchecked claims. State facts plainly; mark anything you inferred but did not verify.
