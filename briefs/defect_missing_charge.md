# Brief: do integrable defects reach the missing topological charges? (Corrigan–Zambon's speculation, tested on species 2 of $a_3^{(1)}$)

Written 2026-12-17. You are a mathematical physicist with expertise in affine Toda solitons, quantum groups, exact S-matrices and integrable defects. The repository is `/home/gustav/Git/affine_toda`. Do not edit any existing file in it. Work in your own scratch directory `referee_scratch/defect_missing_charge/` inside the repository (not `/tmp`, which is lost on reboot), and write your report to `briefs/defect_missing_charge_report.md`. Append one line per finished step to `briefs/defect_missing_charge_checkpoint.md`, so that a fresh agent can resume. Do NOT spawn subagents. Run no git command that changes the index or the working tree, no `quarto render`, and no figure script.

**Resources.** The editor's desktop has 15 GiB of RAM shared with other programs. Run one Python process at a time, under `ulimit -v 2097152`, with `OMP_NUM_THREADS=1` and `timeout`, and use `python3 -u` when you redirect output. If a computation needs more than about 2 GiB, stop and say so in the report: it then goes to the Viking cluster.

## The question

The quantum solitons of species $a$ of $a_n^{(1)}$ fill the fundamental representation $\Lambda^a\mathbb C^h$, whose $\binom ha$ weights are their topological charges. A classical single soliton reaches only the $h/\gcd(a,h)$ weights of one orbit of the rotation $\pi$ (McGhee; `sec-missing-charges` in `part3-classical/11-reality.qmd`, `fig-topological-charges` in `part3-classical/10-solitons.qmd`). The first case with missing charges is species 2 of $a_3^{(1)}$: two of the six weights of $\Lambda^2\mathbb C^4$ are reached, four are not. Which states carry the missing charges is open (gap H11; the book's working hypothesis is `cnj-missing-charge` in `part5-semiclassics/18-thimbles.qmd`).

Corrigan and Zambon suggested that defects may be part of the explanation. Their argument (Corrigan–Zambon 2007, `cz2007`, arXiv:0705.1066: introduction, Sec. 2 after eq. (2.23), Sec. 6 eq. (6.13), conclusion; and 2009, `cz2009a`, arXiv:0902.1307, Sec. 6 after (6.15)):

- Classically a type-I defect absorbs a soliton only at the complex rapidity where the delay diverges, which is real only for self-conjugate species. In sine-Gordon theory the absorbed state becomes a quantum resonance with a finite width (`bcz2005`, Sec. 4).
- In the quantum theory the poles move with the coupling. For some species they describe unstable defect states only in a window of couplings that excludes the classical limit, so these states have no classical counterpart.
- In `cz2009a`, Sec. 6, they write that "not only do real states go missing but unstable states appear unexpectedly. Perhaps these phenomena are related." Their 2007 conclusion names the $\mathbf 6$ of $a_3$ as the case to examine, and asks whether defects give a mechanism that generates the missing states. As far as the editor knows, no one has done this.

Your task is to decide, by explicit computation, whether this speculation can be made precise and true, or must be rejected.

## Three versions to test

State in the report which of these you confirm, refute or leave open, with evidence for each.

- **C1 (literal).** The missing-charge solitons are, or come from, defect resonances. A short argument suggests that this fails: the missing states are stable bulk particles of real mass $M_2$, present at every coupling because the quantum-group multiplets are complete, whereas the resonances are bound to a defect, have complex energy, and the ones without classical counterpart exist only in coupling windows away from $\beta\to0$. Check this argument; do not take it on trust.
- **C2 (dynamical).** In the quantum theory a defect connects the reached charges with the missing ones: a species-2 soliton with a reached charge can come out of the defect, or out of the decay of a defect resonance, with a missing charge.
- **C3 (semiclassical).** The amplitudes of C2 are suppressed as $e^{-\omega S}$ when $\omega=4\pi/\beta^2-1\to\infty$, and the exponent $S$ is the action of a complex classical configuration that carries a missing charge. This would connect the defect picture with `cnj-missing-charge`.

## Why species 2 of $a_3^{(1)}$

1. It is the first species with missing charges. Species 1 and $r$ reach all their charges, so the existing matrices cannot test the question: their quantum tunnelling to classically forbidden charges (`prp-an-transmission`, item 5) stays inside one $\pi$-orbit.
2. It is self-conjugate ($a=h/2$). Without a charged jump it is the one species a type-I defect absorbs at real rapidity $\theta_d$ (`prp-ds-absorption`, item 3), and the quantum pole sits at $\theta_d-\frac{i\pi}{h\omega}=\theta_d-\frac{i\pi}{4\omega}$ (`sec-an-defect-bound-states`, from `cz2009a` (6.13); the book has checked the pole positions only for $a=1$ and $a=r$). So there is a genuine resonance whose decay products can be examined.
3. Its transmission matrix appears to be unknown. Corrigan and Zambon 2011 (`cz2011`, arXiv:1012.4186, end of Sec. 4) note that truncating their $q$-oscillator modules gives $S_{44}$, $S_{\bar4\bar4}$, $S_{4\bar4}$, $S_{64}$, $S_{6\bar4}$, but not $S_{66}$.

## What the book already has

Read these first. Find an id with `grep -rn '{#<id>' part*/`.

- **Conventions.** `sec-conventions` (`01-introduction.qmd`), `eq-q-physical` (ch. 21), `briefs/part8_defects_conventions.md` and the dictionary table `tbl-defect-dictionary` (ch. 39). Corrigan and Zambon's defect matrix is the transpose of the book's, so their species $a$ is the book's $h-a$ in several places; `42-soliton-transmission.qmd` (lines around 214 and 306) records one such relabelling.
- **Classical defects** (`part8-defects/40-defect-solitons.qmd`): the delay `eq-an-defect-delay`, the selection rule `prp-stored-charge` (one-soliton transmission never leaves the $\pi$-orbit), `prp-ds-absorption`, the classical bootstrap `eq-ds-bootstrap`, and `prp-defect-frozen-soliton` (a type-I$_-$ and a type-I$_+$ defect at complex-conjugate parameters act as a frozen soliton of species $c$ and carry exactly $M_c(\cosh\theta_c,\sinh\theta_c)$).
- **Quantum transmission** (`part8-defects/42-soliton-transmission.qmd`): the Weyl module `eq-dt-weyl`, `prp-an-transmission` (the matrices $M_V$, $M_{\bar V}$, their uniqueness, the triangle relation, the selection rule and tunnelling), the scalar factor `eq-dt-g`, the bootstrap `eq-dt-bootstrap` (species $r$ as the fusion of $r$ vector solitons at the fusing angle $2\pi/h$, checked for $a_2$ and $a_3$), `sec-an-defect-bound-states` with the corrected windows `eq-dt-window` and `prp-a2-unstable`.
- **The sine-Gordon template** (`part8-defects/38-defect-sine-gordon.qmd`): the resonance at $\theta_d-\frac{i\pi}{2\lambda}$, the odd-sector matrix obtained by the bootstrap at the resonance, its non-unitarity, and its width compared with the unstable mode of the odd jump (`sec-sg-defect-spectrum`, `prp-sgd-odd-jump`).
- **Missing charges and saddles**: `sec-missing-charges`, `sec-which-saddles-contribute`, `cnj-missing-charge`, and open problem 4 of `outlook/51-outlook.qmd`.
- **Scripts** (copy to your scratch directory before running; do not run them in place if they write files): `code/defect_common.py` (`an_weyl_module`, `an_T_vector`, `an_solve_intertwiner`, `an_triangle_residual`, `an_scalar_g`, `an_scalar_gbar`), `code/defect_an_transmission.py` (`fusion_map`, `fused_check`, `sector_blocks`, `theta_pole`, `unstable`, `kernel_bootstrap`), `code/defect_solitons_an.py` (classical delays, charges and absorption), and the Part VI R-matrix code in `code/rmatrix/` and `code/an_soliton_scalar.py`. Their rows in `code/README.md` say what each checks. Under Rule 1 of `AGENTS.md` these scripts are not evidence for your conclusions: write your own checks from the definitions, and use the book's scripts only as a cross-check.

## Plan

1. **The transmission matrix of the $\mathbf 6$.** Construct $T_{\Lambda^2}(\theta)$ for the type-I$_-$ defect of $a_3^{(1)}$ by fusing two vector-soliton matrices at $\theta\pm\frac{i\pi}4$ and projecting onto $\Lambda^2V$, as `fused_check` does for $\bar V=\Lambda^3V$. Determine its scalar factor by the bootstrap, $g_{\Lambda^2}(\theta)=g(\theta+\frac{i\pi}4)\,g(\theta-\frac{i\pi}4)$, and check it against crossing. Cross-check the matrix part independently, by solving the $U_q(\mathfrak b^-)$ intertwining equations $\Lambda^2V(\theta)\otimes\mathcal W\to\mathcal W\otimes\Lambda^2V(\theta)$ directly on weight-preserving entries. Check the triangle relation with the $\Lambda^2\Lambda^2$, $\Lambda^2V$ and $V\Lambda^2$ R-matrices of Part VI. Repeat for type I$_+$.
2. **Which charges are reached.** From `prp-stored-charge`, identify the two weights of $\Lambda^2\mathbb C^4$ on the classical $\pi$-orbit in the book's labels, and the four missing ones; derive this yourself rather than assuming the labelling. Then read off from $T_{\Lambda^2}$, sector by sector in the total charge:
   - which entries take a reached charge to a missing one, and the reverse;
   - whether these entries vanish identically, or are nonzero;
   - how their size, relative to the largest entry of the block, scales as $\omega\to\infty$ at fixed real $\theta\ne\theta_d$, and at $\theta=\theta_d$. Fit the decay to $e^{-\omega S(\theta-\theta_d)}$ and find $S$ in closed form if you can.
   This step decides between the three outcomes: exactly zero (the defect is blind to the missing charges, and C2 fails), exponentially small (tunnelling, go to step 4), or of order one as $\omega\to\infty$ (then the classical limit of the quantum matrix disagrees with `prp-stored-charge`, which needs an explanation).
3. **The resonance and its decay.** At the species-2 pole $\theta_P=\theta_d-\frac{i\pi}{4\omega}$ (confirm its position and order from your scalar factor), compute the rank of the residue of $T_{\Lambda^2}$ and the charge content of its image: does the excited defect, the even defect with an absorbed species-2 soliton, carry missing weights? Bootstrap the transmission matrix of the excited defect as in `sec-sg-defect-spectrum`, check whether it is unitary, and compute the branching fractions of its decay into species-2 solitons with reached and with missing charges, as functions of $\omega$. Check the window of couplings in which the state has $\operatorname{Re}E>0$, $\operatorname{Im}E<0$ against `eq-dt-window`. Treat also the other poles of $g_{\Lambda^2}$ near the physical strip.
4. **The classical side.**
   - Can a classical type-I defect carry a jump equal to a missing weight of $\Lambda^2$ (`eq-ds-class-shift`, `eq-ds-class-energy`)? If so, what can it emit, at which rapidity, and with which charge?
   - Take a type-I$_-$ and a type-I$_+$ defect at complex-conjugate parameters (`prp-defect-frozen-soliton`) with $c=2$, and with their classes and jumps allowed to vary. Does the pair ever carry a total jump equal to a missing weight? Then unfreeze it: a defect is a Bäcklund transformation frozen at a point, so the same pair of parameters, applied to the vacuum by Bianchi permutability, gives a bulk configuration. Is that configuration a complexified two-soliton bound state at the fusing angle, the object of `cnj-missing-charge`, and what are its charge and its action?
   - If step 2 gave an exponent $S$, compare it with the actions you find here.
5. **Assessment.** Give a verdict on C1, C2 and C3, and say what the result means for `cnj-missing-charge`. If C2 holds with tunnelling, say whether the defect provides a practical way to compute the missing-charge saddles. If it fails, state the negative result precisely, since it would justify a sentence in the book.

Steps 1 and 2 come first and should be finished and checkpointed before you start step 3. If step 2 shows that the defect is exactly blind to the missing charges, do step 3 only far enough to confirm that the residue respects the same block structure, then go to step 5.

## Literature and prior art

Read the arguments in `cz2007`, `cz2009a` and `bcz2005` at the places cited above (arXiv PDFs are public; quote exact lines in the report). Before calling any result new, search for later work on $a_r$ defect transmission beyond the vector representation and on defects and missing charges, including at least: Corrigan and Zambon after 2011 (`cz2012` and their later papers), Robertson (`robertson2014a` and related), Bristow and Bowcock (`bristow_bowcock2017`), Weston (`weston2010`), Penati and Polvara (`penati_polvara2019`), Bajnok and Simon (`bajnok_simon2008`), the papers that cite `cz2009a` on INSPIRE, and the editor's own papers. Remember that several "new" R-matrices turned out to be in Delius–Gould–Zhang (`dgz1996`). For the classical missing charges: McGhee (`mcghee1994`), and Hollowood's construction of the quantum multiplets.

## Known traps

- **Roots of unity.** `code/defect_an_transmission.py` uses $\omega=\gamma=1.37$ by default. That is rational, so $q$ is a root of unity, where representations degenerate and intertwiner solves can return garbage. Use generic values such as $\omega=\sqrt2$, $e/2$ or $\pi/2$, and confirm every result at a second generic value.
- **The sign of $q$.** $q=-e^{-i\pi\omega}$ (`eq-q-physical`). Part VI's coproduct is opposite to chapter 7's. Do not drop the sign "because it does not matter": the species-2 multiplet has even soliton number, where $q\to-q$ is often invisible, and that is exactly when the slip goes unnoticed.
- **Corrigan–Zambon labels.** Their defect matrix is the transpose of the book's, and their species labels differ from the book's in places (`tbl-defect-dictionary`). Their printed windows in `cz2009a` Sec. 6 are wrong for $a<\frac h2$ (see the corrections list at the end of `42-soliton-transmission.qmd`).
- **Poles.** Small residues hide poles. Determine pole orders from the structure of the scalar factor and confirm them with $1/\varepsilon$ scaling, not with a print threshold. At the resonance the residue of $T_V$ already has rank $h-1$, not 1.
- **Large tensor products.** The Weyl module is infinite-dimensional; truncate on interior labels, as `sector_blocks` does, and restrict the unknowns to weight-preserving entries.
- **Exponential suppression.** To measure $e^{-\omega S}$ use moderate $\omega$ (up to about 20) and fit; at large $\omega$ the entries fall below double precision, so use `mpmath` there.

## Report

Header: date, model, and the commit you worked from. For each step: what you computed, the script that does it (in `referee_scratch/defect_missing_charge/`, printing one `PASS` or `FAIL` line per check), its output, and your conclusion. Then the verdicts on C1–C3, the prior-art findings with exact quotations, and a list of statements you would propose for the book, each with a suggested status label (`README.md` defines them) and the evidence behind it. Recommend [Theorem] only for a complete proof. Do not draft book text beyond these statements.
