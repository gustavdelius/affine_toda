# Brief: referee pass on the $a_{2n-1}^{(2)}$ scalar factor from the lattice (chapter 25, PR #82)

You are an adversarial mathematical-physics referee. You are working in the repository of a Quarto book on affine Toda field theory. Use branch `claude/smatrix-prior-art` at commit `226bd3e` (worktree `.claude/worktrees/smatrix-prior-art`), or a throwaway copy of it made by `briefs/run_referee_agy.sh`. Later commits on the branch add only this brief.

**Rules.**
- Other agents may be editing files in this worktree at the same time.
- Do not edit any existing file, and do not run figure scripts in a shared worktree (they overwrite tracked SVGs in place).
- Do not run git commands that change the index or the working tree (no commit, checkout, stash, reset, rebase or restore).
- Do not run `quarto render`.
- Do not spawn subagents.
- Write scratch scripts only under `referee_scratch/a2n_lattice_phase/`.
- Write the report to `briefs/referee_a2n_lattice_phase_report.md`.
- Keep any local process under about 2 GB of memory (`ulimit -v 2097152`), use one BLAS thread, and run one job at a time. The desktop is shared. Nothing here should need more.

## Context

PR #82 integrates a Codex prior-art report (`briefs/soliton_smatrix_prior_art_report.md`). That report derived, from the regime-I lattice equations of Vernier, Jacobsen and Saleur (VJS), the scalar factor of the $a_{2n-1}^{(2)}$ spinor-soliton S-matrix for every $n$. Claude added this to chapter 25 as a new section and a new proposition, in commit `6507afa`. See `git show 6507afa -- part6-soliton-smatrices/25-a2n-solitons.qmd`.

The claims under review are:

- **`sec-a2n-lattice-phase`** in `part6-soliton-smatrices/25-a2n-solitons.qmd`. It sets up the problem as follows:
  - VJS (37) written as $\sigma+\sigma^h=r\,e_1+K\sigma$, with the stated correction of its last term in the equation for sea $n-1$;
  - the variables $g,b,\kappa,L,r,s$;
  - the tridiagonal form of $1-K$, its leading principal minors $r^k\sinh((k+1)b)/\sinh b$, and $\det(1-K)=2sr^{n-1}\cosh L$;
  - the dressed source $1/(2\cosh L)$ and the kernel $D(u)$ of `eq-a2n-lattice-kernel`;
  - the rapidity identification $\theta=\pi\lambda/(T\gamma)$ and $tu=-i\nu\lambda$, from the pole at $u=i\pi/T$;
  - the sentence that at $n=2$, $D$ is the kernel with which VJS (58), (61) reproduced $F_{11}$ of Gandenberger–MacKay.
- **`prp-a2n-lattice-phase` [Proposition, sketch]** and its proof outline. For imaginary $t$, up to its constant sign, $\log F(t)=2\int_0^\infty\frac{du}{u}\sinh(tu)D(u)$, where $F=c\,f$ is the scalar factor of `sec-scalar-factor` (ch. 22) with zeros $a_j=(2j-1)\omega+j-1$.
- **The paragraph after the proposition** on what `code/vernier/lattice_phase.py` checks.
- **The interpretive paragraph.** It says the identity is exact, but that its physical reading needs two assumptions: the scaling identification, and that two holes of sea $n$ scatter in the highest-weight channel $\Lambda^n$. Given both, it says the lattice reproduces the scalar factor "including its lifts", but not the other channels. It also distinguishes the two $q$'s.
- **The Notes of chapter 25.** They credit VJS with the $n=2$ comparison and call the derivation for every $n$ new. They also state the misprint in VJS (37).
- **The VJS (37) item in Appendix D** (`appendices/D-corrections.qmd`, the `@vernier2016` entry).
- **The new [Proposition, sketch] item in Appendix E** (`appendices/E-original-results.qmd`, Part VI).

The drafter's check script is `code/vernier/lattice_phase.py`: 16 checks, about 90 s, mpmath. It is the drafter's check, not evidence. The referee scripts of the prior-art report are in `briefs/soliton_smatrix_prior_art_report_scripts/`. They are not evidence either. The report's §3 contains a longer version of the derivation. You may read it, but check every step yourself.

The drafter's own flags for you:
- The proof outline compresses several steps of the report's §3.5, which are:
  - the cutoff with the last factor at weight one half;
  - the endpoint term for $a_n=T$;
  - the claim that the remainder vanishes.

  Is the outline complete enough for a specialist? Does the truncation used in the proof define the same function as the regularization with the offset $r$ described in `sec-scalar-factor`?
- The orientation and sign of the Fourier transform were taken from VJS (25), (58) and (61). They were checked only at $n=2$, through VJS's own comparison with Gandenberger–MacKay.
- The second physical assumption, that holes of sea $n$ scatter in the channel $\Lambda^n$, is stated as an assumption. VJS read the case $n=2$ this way.
- The claim that the misprint in VJS (37) is in both the arXiv and the journal version rests on the journal text in `papers/`.

## Notation

- **Coupling.** The book writes $\omega=4\pi/\beta^2-1$, for imaginary coupling $i\beta$, with longest roots of squared length 2. Chapter 25 writes $\omega=2\pi/\beta^2-1$ with the twisted convention (longest root of squared length 4), which is the same number. VJS have $\beta_{\rm VJS}^2=4\gamma$ (longest root squared 4), hence $\beta_{\rm book}^2=8\gamma$ and $\omega=\pi/(2\gamma)-1$. Regime I is $0<\gamma<\pi/2$.
- **Period and rapidity.** $T=(2n-1)\omega+n-1$, $t=T\theta/(i\pi)$ and $x=e^{2\pi it}$. The physical strip is $0<t<T$, and real $\theta$ gives imaginary $t$.
- **Scalar factor.** $F=c\,f$ of `sec-scalar-factor`. Here $c(t)=\prod_j\sin\pi(t-a_j)$ (not the report's auxiliary $c$), and $f$ is the Gamma product. The normalization is $F(t)F(-t)=1$ and $F(0)=-1$.
- **Two deformation parameters.** The lattice has $q=e^{i\gamma}$ ($U_q(a_{2n-1}^{(2)})$). The S-matrix has the physical $q=e^{-i\pi^2/(2\gamma)}$ ($U_q(b_n^{(1)})$, `eq-q-physical`, ch. 21). The identity relates couplings, not $q$'s.
- **Clashes.**
  - VJS call the Fourier frequency $\omega$; the chapter calls it $\nu$, with $u=\gamma\nu$.
  - VJS call the densities $\rho_j$; the chapter writes $\sigma_j$, because $\rho_k$ are the R-matrix eigenvalues in chapter 25.
  - The chapter's $\kappa=(\omega+1)u/2$ is the report's $c$.
  - VJS's $\lambda$ is the lattice rapidity, not the $\lambda$ of Gandenberger–MacKay ($\lambda_{\rm GK}$ in VJS (60)).
- **Channels.** $\check R=\sum_k\rho_kP_{\Lambda^{n-k}}$ with $\rho_0=1$ on $\Lambda^n$, the top exterior power, which contains the tensor square of the highest weight of the spinor.

## Read first

- `01-introduction.qmd` (`sec-conventions`) and `README.md` ("Status labels").
- Ch. 21 (`eq-q-physical`), ch. 22 (`sec-amplitude-and-gradation`, `sec-scalar-factor`, `sec-integer-lifts`) and ch. 25 in full (`sec-sm-a2n`).
- Sources, as text files in `papers/` if `run_referee_agy.sh` copied them, else `~/referee-copy/papers/`:
  - VJS, arXiv:1601.01559 (`vernier2016`), and its journal version (Nucl. Phys. B 911 (2016) 52), `vernier_jacobsen_saleur_NPB911_journal.txt`;
  - Gandenberger–MacKay, hep-th/9506169 (`gm1995`), eq. (18) for $F_{11}$;
  - Delius–Gould–Zhang, hep-th/9405030 (`dgz1994`), eqs. (4.21)–(4.25);
  - Gandenberger–MacKay–Watts, hep-th/9509007 (`gmw1996`), for the method behind the scalar factor.

  The text files come from `pdftotext`, so equations are mangled. Reconstruct a formula only when the surrounding text fixes it unambiguously, and say so. If a source cannot be read, mark every citation of it "unclear"; do not reconstruct what it probably says.
- To find an object: `grep -rn '{#<id>}' part*/ appendices/ outlook/ *.qmd`.

## Evidence rule

For each item, do one independent computation: a derivation written out, or a script of your own written from the book's definitions and VJS's printed equations. You may run the book's scripts for comparison, but they are not evidence. A verdict without its own evidence counts as "unclear". `briefs/referee_defects_38_40_report.md` shows the expected depth. Never use $\omega$ values with short decimals, because rational $\omega$ is a root of unity; use $\sqrt2$, $e/2$ or similar.

## Items (most important first)

1. **The proposition and its proof** (`prp-a2n-lattice-phase`).
   - Write out the proof in full from the outline: the reflection formula, the odd part, the log-Gamma integral, the geometric sums, the truncation and the endpoint term for $a_n=T$. Give every step that the outline skips.
   - Is the stated range ("for imaginary $t$", $\omega>0$) the range where the proof works? Is "up to its constant sign" the only ambiguity?
   - Does the truncation in the proof define the same $F$ as the regularization of `sec-scalar-factor`, which uses an offset $r$ and normalizes by $F(t)F(-t)=1$? If the two differ by a $t$-dependent factor, the proposition is wrong as stated.
   - Is **[Proposition, sketch]** right? Could the full proof support **[Theorem]**, or should the label be weaker? Recommend [Theorem] only if you have written the complete proof yourself.
2. **The lattice side** (`sec-a2n-lattice-phase`, `eq-a2n-lattice-kernel`).
   - From VJS (37) as printed, with the stated correction, write down $1-K$ and check every entry against the chapter's description (diagonal, off-diagonal, the special entries between rows $n-1$ and $n$, and the source).
   - Derive the minors, $\det(1-K)$, the dressed source and $D(u)$, by hand for general $n$, and numerically at $n=2,3,4$ and one larger $n$.
   - Check $D(0)$ and the large-$u$ behaviour, which needs $D\to0$ for the integral to converge.
   - Check the rapidity identification: the nearest pole of the source, the mass scale, and $tu=-i\nu\lambda$.
3. **Sign and orientation.**
   - From VJS (25), (58) and (61), decide independently which sign of $D$ goes with $\log F$, and check that it gives $F$, not $1/F$.
   - At $n=2$, compare $2\int_0^\infty\frac{du}{u}\sinh(tu)D(u)$ numerically with Gandenberger–MacKay's $F_{11}$ (their eq. (18)) in their variables. The book's chapter 25 equals their amplitude at $n=2$.
   - Is VJS's own identification at $n=2$ quoted correctly in the chapter (eqs. (58)–(63))?
4. **The physical reading.**
   - Is it right that two holes of sea $n$ with no further excitations scatter in $\Lambda^n$? Argue from the structure of the Bethe ansatz (which states carry the highest weight), or say why this cannot be settled from the lattice equations alone.
   - Is "including its lifts" justified? The lifts $a_j$ are fixed only mod 1 by crossing. Does the lattice kernel fix them uniquely? Test this, for example by shifting one $a_j$ by $\pm1$ and comparing kernels.
   - Is the sentence on the two $q$'s correct?
   - Does the opening sentence of `sec-a2n-lattice`, "it agrees exactly with the S-matrix of this chapter", now overclaim?
5. **The VJS (37) misprint** (Appendix D and the chapter).
   - Read (37) in both the arXiv and the journal text yourself and quote the term.
   - Check that (38), (52) and (87) require $\rho_n$.
   - Is "misprint" the right category? Does anything in VJS's later sections use the printed (37)?
6. **The script claim.** The paragraph after the proposition says that `code/vernier/lattice_phase.py` checks five things, "to $10^{-24}$ for $n=2,3,4,5,8$". Read the script and say whether it checks what the text says. In particular:
   - does it build $1-K$ from (37) independently of the closed form?
   - does its Gamma-product derivative use the lifts of the chapter?
   - does the integral cutoff at $u=80$ affect the result?
   Run it once for comparison.
7. **Prior art and novelty.**
   - The Notes and the Appendix E item call the derivation for every $n$ new, and credit VJS with the comparison at $n=2$. Search for later work that derives the $a_{2n-1}^{(2)}$ soliton S-matrices or scalar factors from the lattice for general $n$, including:
     - papers by Vernier, Jacobsen, Saleur, Frahm, Robertson, Martins and Nepomechie on $a_{N-1}^{(2)}$ chains after 2016;
     - papers on the $D_2^{(2)}$/$a_3^{(2)}$ black-hole sigma models that discuss S-matrices;
     - work on the $U_q(b_n^{(1)})$ or $U_q(a_{2n-1}^{(2)})$ spinor S-matrices from the Bethe ansatz.

     Quote the closest prior statement, or say that none was found.
   - Check the sentence "We found no earlier S-matrix for $n\ge3$" in the Notes.
8. **Citations.**
   - Do VJS Secs. 3.4 and 3.7 say what the chapter attributes to them? Quote the lines.
   - Is "the regime-I lattice equations for every $n$" accurate?
   - Do DGZ (4.21)–(4.25) give the other channel ratios, as the interpretive paragraph says?

## Report format

- Header: the date, your model, and the commit reviewed (`226bd3e`).
- One section per item. Each gives a verdict (correct / wrong / unclear), your computation and its output, and for errors replacement text with file and line. Say whether the label is justified.
- A section listing the claims you did not check, and why.
- A section of other observations, each labelled as unverified.
- Copy your scripts' paths (under `referee_scratch/a2n_lattice_phase/`) into the report.
