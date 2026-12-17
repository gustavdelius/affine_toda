---
name: viking
description: Run a heavy computation (Python, Lean or any command) on the University of York's Viking cluster instead of the editor's desktop, and bring the log and results back. Use when a check script or scan needs more than about 2 GiB of memory, more than a few minutes of CPU, or several cores, when building the Lean projects in lean/, or when asked to run something on Viking or "on the cluster".
---

# Running a job on Viking

The editor's desktop has 15 GiB of memory and 4 cores, shared with browsers and several agents. One Python script that grew to 7.6 GiB once rebooted it and killed every session. Viking is York's Slurm cluster. The launcher `scripts/viking` (next to this file) sends a snapshot of the files a job needs to Viking over the editor's open SSH connection, submits it to Slurm, waits, and copies the log and results back.

Below, `V` is the absolute path of the launcher in the checkout you are working in, for example

```bash
V=/home/gustav/Git/affine_toda/.claude/skills/viking/scripts/viking
```

## When to use it

- **Use Viking** for a job that may need more than about 2 GiB, runs for more than a few minutes, scans many parameter points, or builds Lean with Mathlib.
- **Run locally** a check that takes under a minute and little memory. Queueing and staging take 15 s to a few minutes, so Viking does not pay for small jobs. Cap local runs: `ulimit -v 2097152`, `OMP_NUM_THREADS=1`, `timeout`.
- Results from Viking are evidence in the same way as local results. Rule 1 of `AGENTS.md` and the referee evidence rule are unchanged.

## 1. Check the connection

```bash
ssh -S ~/.ssh/toda-viking -O check viking.york.ac.uk
```

"Master running" means you can go on. Otherwise stop and ask the editor to run `.claude/skills/viking/scripts/connect` in their own terminal, on campus or the York VPN, and to leave it open. Never ask for a password or a one-time code, and never try to log in yourself. Several agents share one connection; never close it.

The launcher reads the York username and the Slurm account from `~/.config/toda-viking.json` (`{"user": ..., "account": ...}`), which is kept out of the public repository. If it is missing, ask the editor for it. Never write the username or account into a tracked file.

Codex and Gemini sandboxes may block the SSH socket or the network. Ask for permission for the launcher command itself; do not work around the sandbox.

## 2. Prepare the job

A job is a command run in a copy of a *project directory* holding only the files you name with `--input` (repeatable, files or directories, relative to the project directory). Hidden files, `__pycache__` and `.pyc` are skipped; symlinks are refused. Nothing else of the checkout is sent, and nothing is written back to it.

- **Project directory.** Use the worktree root to run a book script, so its relative paths and imports work. Use your own scratch directory for your own script.
- **Inputs.** Send the script and every file it reads or imports. For a book script, `-i code` (about 5 MB) covers all helpers.
- **Outputs.** The job starts in its copy of the project directory. Files it writes there stay on Viking. Write results to the directory in `$VIKING_OUT`; everything there, and the full Slurm log with standard output, comes back. Print one `PASS` or `FAIL` line per check, as locally.
- **Python.** `--python` loads Python 3.13 with numpy, scipy, sympy and mpmath (modules `SciPy-bundle/2025.06-gfbf-2025a` and `sympy/1.14.0-gfbf-2025a`). Matplotlib and anything installed in the editor's `~/.local` are not there. Do not run figure scripts on Viking. Use `--module NAME` for other environment modules. Ask the editor before installing packages on Viking.
- **Resources.** `--cpus N` (default 1), `--mem G` total GiB (default 4 per CPU), `--minutes M` (default 15). The job is killed at the time limit or the memory limit, so add a margin; very large requests queue longer. The job sets `OMP_NUM_THREADS` and the BLAS thread counts to the CPU count. Use the cores inside one job (`multiprocessing` with `int(os.environ["SLURM_CPUS_PER_TASK"])` workers) rather than submitting many tiny jobs. Keep at most a few jobs in the queue at once.
- **Trust.** The job runs under the editor's account and allocation. Send only code from the repository or written by you in this task, never code downloaded from elsewhere, and no credentials or personal data.

Check what will be sent with `--dry-run`, which prints the inputs, the job script and the `sbatch` line without connecting:

```bash
cd /path/to/worktree
"$V" run . --python -i code --name heat --minutes 10 --dry-run -- python3 -u code/oneloop/heat_trace_checks.py
```

## 3. Submit and wait

`--out DIR` names a new local directory for the receipt, log and results; the launcher refuses an existing one. Put it in ignored scratch space: `referee_scratch/<tag>/viking/<run>/` for a referee, the worker's own scratch subdirectory for a Claude worker. Never put it in a tracked directory or `/tmp`.

```bash
"$V" run . --python -i code --name heat --minutes 10 --out referee_scratch/<tag>/viking/heat1 --detach -- python3 -u code/oneloop/heat_trace_checks.py
"$V" wait referee_scratch/<tag>/viking/heat1
```

Submit with `--detach`, then run `wait` in the background (Claude Code: `run_in_background`), because a job can sit in the queue longer than a foreground command may run. `wait` polls Slurm every 15 s, then saves `slurm.log` and `results/` into the directory, prints the end of the log and exits 0 only for a job that completed with exit code 0.

Then read the whole `slurm.log`, not only its tail. It ends with Slurm's efficiency report, whose "Memory Utilized" line tells you how much memory to request next time. Record the job ID (in `job-id`) next to the result in your report or checkpoint.

## 4. When something goes wrong

- **Never resubmit blindly.** If the connection dropped or you are unsure whether a job was submitted, check first. A job keeps running when the connection closes.
  - `"$V" status DIR` prints the Slurm state and the end of the log of the job in DIR.
  - `"$V" jobs` lists the queue and the jobs of the last two days.
  - `"$V" wait DIR` resumes waiting and fetching, also from a fresh session.
- `"$V" cancel DIR` cancels a job you submitted by mistake; then run `status` to see its log.
- `OUT_OF_MEMORY` or `TIMEOUT`: resubmit to a new `--out` with more `--mem` or `--minutes`, after checking the efficiency report.
- `"$V" probe` prints the login node, the user and the Slurm accounts; use it to test the connection and the config.
- If the remote command fails with an SSH error, the connection may have closed; check it as in step 1.

## Lean

`"$V" lean PROJECT [TARGETS…]` builds a Lake TOML project with a pinned Lean release, such as `lean/affine_toda` or `lean/toda_lattice`. It sends the regular `.lean` files, `lean-toolchain`, `lakefile.toml` and `lake-manifest.json`, fetches the Mathlib cache for the imports, and caches dependencies and build artefacts on Viking between jobs. Jobs sharing a cache queue behind each other.

```bash
"$V" lean lean/toda_lattice --check FiniteVolume.lean --out DIR --detach   # one file, warnings as errors
"$V" lean lean/affine_toda TodaClassical AuditClassical.lean --cpus 8 --minutes 60 --out DIR --detach
```

Targets other than `Audit*.lean` are Lake build targets. Each `Audit*.lean` is then run with warnings as errors; its output comes back as `results/<file>.log`, and the job fails if it uses `sorryAx`. Compare its axiom list with the recorded `audit-*.txt` yourself. The repository's full verifiers (`code/check_affine_lean.py`, `code/check_toda_lean.py`) live outside the Lake projects and are not run.

## Where things are on Viking

Each run gets a directory `~/scratch/viking-jobs/<run>/` holding the job script, the input copy in `work/`, `results/` and the Slurm log; `job.json` in the local directory names it. Lean caches live under `~/scratch/affine-toda-lean/`. York purges inactive scratch, so keep everything that matters locally.
