# Brief: referee pass on the $f_4^{(1)}$ soliton amplitude and its breathers (chapter 27, PR #80)

You are an adversarial mathematical-physics referee. You are working in the repository of a Quarto book on affine Toda field theory, on branch `claude/f4-particle2` at commit `ac6391f` (worktree `.claude/worktrees/f4-particle2`, or a throwaway copy of it made by `briefs/run_referee_agy.sh`).

**Rules.**
- Other agents may be editing files in this worktree at the same time.
- Do not edit any existing file, and do not run figure scripts in a shared worktree (they overwrite tracked SVGs in place).
- Do not run git commands that change the index or the working tree (no commit, checkout, stash, reset, rebase or restore).
- Do not run `quarto render`.
- Do not spawn subagents.
- Write scratch scripts only under `referee_scratch/f4_breathers/`.
- Write the report to `briefs/referee_f4_breathers_report.md`.
- Keep any local process under about 3 GB of memory (`ulimit -v 3000000`). The desktop is shared. If the `viking` skill (`.claude/skills/viking/SKILL.md`) works in your sandbox, you may use it for heavier jobs; otherwise scale your computations down (fewer rapidities, one coupling) and say so.

## Context

Chapter 27 (`part6-soliton-smatrices/27-f4-solitons.qmd`, `sec-sm-f4`) previously concluded that no amplitude in the $\mathbf{27}$ family of $f_4^{(1)}$ solitons has the right breathers. PR #80 replaces that conclusion. It was drafted by Claude in commits `7749032` and `ac6391f`. See `git diff fc73246 ac6391f -- part6-soliton-smatrices/27-f4-solitons.qmd` and `git log --stat fc73246..ac6391f`, ignoring the merge commits from main.

The claims under review are:

- `sec-soliton-masses-one-loop` and `eq-f4-zeros`. The one-loop soliton masses fix the integer lifts of the zeros of the scalar factor. The result is $T=6\omega+\tfrac32$, with zeros at $\omega$, $3\omega+\tfrac12$, $4\omega+1$ and $T$ (the choice $j=0$).
- `sec-f4-amplitude` and `eq-f4-two-h`. The claims are:
  - unitarity;
  - simple poles with residue ranks 378, 79, 27 and 1;
  - a finite CDD factor $Z$ relative to the minimal amplitude, with $Z(\theta+i\pi/3)Z(\theta-i\pi/3)=Z(\theta)$;
  - a crossing factor $+1$, inferred, not computed;
  - the soliton masses of the $\mathbf{27}$, $\mathbf{79}$ and $\mathbf{378}$ equal CDS $m_1,m_2,m_3$ at $(H,H')=(H_s,H_b)$, with $H_s=2T/\omega$, $H_b=2T/(\omega+\tfrac12)$ and $1/H_s+1/H_b=1/6$.
- `sec-f4-breather`, `eq-f4-breather-labels` and **`prp-f4-breather` [Numerical]**. These are the main new result. The lowest breathers of $V=\mathbf{27}$, $U=\mathbf{79}$, $Z=\mathbf{3732}$ and $Y=\mathbf{378}$ are CDS particles 2, 1, 3 and 4. Further, $S_{\mathcal B_a\mathcal B_b}=S_{ab}|_{H=H_b}$ for $a\in\{1,2,4\}$ and $b\in\{1,\dots,4\}$. The section also contains:
  - the singlet positions ($U$: $T-\tfrac12$, with a second singlet at $T-1$; $Y$ and $V$: $T-1$);
  - the stated assumption that the $Z\otimes Z$ singlet is at $T-\tfrac12$;
  - the tree, one-loop and all-orders bullets;
  - the paragraph on MacKay's mass formula.
- `sec-f4-minimal`. The minimal amplitude is excluded at one loop.
- The discussion row and open problem 1 in `sec-sm-discussion`, the Notes, and the novelty sentence there.
- Matching sentences elsewhere. Find them with `grep -rn "prp-f4-breather\|sec-f4-breather\|sec-sm-f4" --include=*.qmd .`. They are in chapters 14, 20, 21 and 23, chapter 45 (`part9-foundations/45-twelve-gaps.qmd`, H10), `outlook/51-outlook.qmd`, `01-introduction.qmd`, `preface.qmd` and `part6-soliton-smatrices/part.qmd`.
- Appendix E (`appendices/E-original-results.qmd`). One [Numerical] item cites `prp-f4-breather`.

The drafter's check scripts are in `code/rmatrix/smatrix/` and indexed in `code/rmatrix/README.md`. They are the drafter's checks, not evidence.
- `f4lifted.py`: 9 checks, about 5 minutes. It needs `f4rep.py` and `e6tw.py` run first with the same `OMEGA` environment variable; these write `f4rep_w<OMEGA>.npy` and `e6rep_w<OMEGA>.npy`.
- `f4tree.py`: 15 checks, seconds.
- `f4breathers.py`: 28 checks, about 20 minutes and 5 GB with 4 cores. Its last run passed every check on Viking at $\omega=\sqrt7$ and $\omega=e$ (jobs 39579985 and 39579986).
- Older scripts cited in the chapter: `f4sol.py`, `f4boot.py`, `f4rescan.py`, `f4order.py`, `oneloop_ratio.py`, `direct_lagrangian.py`, `d42vec.py` and `vec_calib.py`.

The drafter's own flags for you:
- $S_{33}$ is not tested.
- The $Z\otimes Z$ singlet position is assumed.
- The crossing factor of the lifted amplitude is inferred from the minimal amplitude's $+1$, not computed.
- $j=0$ is chosen, not derived.
- The breather–breather amplitudes are computed as products over the constituents of the second breather of brute-force breather–$\mathbf{27}$ scalars. Whether this is a valid fusion procedure is part of item 2.
- An earlier internal derivation of the same identification, by a different method (scalar second differences), is in `briefs/soliton_bootstrap/` (`first.md`, `breathers.md`). You may read it. It is not evidence and not prior art.

## Notation

- **Coupling.** $\omega=4\pi/\beta^2-1$, for imaginary coupling $i\beta$. The physical $q=-e^{-i\pi\omega}$ (`eq-q-physical`, ch. 21). The scripts use $q=e^{-i\pi\omega}$. Whether that sign matters for any claim here is part of item 1.
- **Amplitude.** $S(\theta)=F(t)\,\check R(x)$, with $t=T\theta/(i\pi)$, $x=e^{2\pi i t}$ and $T=6\omega+\tfrac32$. $F=c\,f$ is the Gamma-product scalar factor of `sec-scalar-factor` (ch. 22), normalised by $F(t)F(-t)=1$ and $F(0)=-1$.
- **The map $\check R$.** It maps $V(x_1)\otimes V(x_2)\to V(x_2)\otimes V(x_1)$. The coproduct is $\Delta e_i=e_i\otimes1+K_i\otimes e_i$ and $\Delta f_i=f_i\otimes K_i^{-1}+1\otimes f_i$, with the spectral parameter on $e_0$ and $f_0$.
- **R-matrix poles** on the $\mathbf{27}=\mathbf{26}\oplus\mathbf1$ of $U_q(e_6^{(2)})$: $q^{-2}$ ($\mathbf{378}$), $-q^{-6}$ ($\mathbf{79}$), $q^{-8}$ ($\mathbf{27}$, self-fusion at $2\pi/3$) and $-q^{-12}$ (singlet and crossing point).
- **CDS blocks** [@corrigan1993, hep-th/9304065]: $(x)=\sinh(\tfrac\theta2+\tfrac{i\pi x}{2H})/\sinh(\tfrac\theta2-\tfrac{i\pi x}{2H})$, $\{x\}=\frac{(x-1)(x+1)}{(x-1+B)(x+1-B)}$, $[x]=\{x\}\{H-x\}$ and $H=12+3B$. The chapter compares with the *expanded* amplitudes. The compact CDS form of $S_{33}$ reportedly contains a misprint ("$H/2+11$" for "$H/2+1$"); check this yourself before relying on either form.
- **Breather masses.** A breather of a soliton of mass $M_X$, from a singlet at relative position $t=T-s$, has mass $2M_X\sin(\pi s/2T)$.
- **Clashes.** The book's $H$ for $f_4^{(1)}$ is CDS's $H$. CDS's $H'$ is related by $1/H+1/H'=1/6$. "Particle $a$" always means CDS's labelling.

## Read first

- `01-introduction.qmd` (`sec-conventions`) and `README.md` ("Status labels").
- Ch. 21 (`eq-q-physical`), ch. 22 (`sec-scalar-factor`, `sec-integer-lifts`, `sec-breather-test`), ch. 14 (`tbl-floating-h`) and ch. 13 (`eq-b-of-beta`).
- Ch. 20 (`sec-one-loop-masses-folded`) for the one-loop soliton masses.
- Ch. 23 (`sec-g21-solitons`) for Takács's $g_2^{(1)}$ analogue.
- Ch. 24 (`sec-breather-particle-identification`).
- Sources, as text files in `papers/` if `run_referee_agy.sh` copied them, else `~/referee-copy/papers/`:
  - Corrigan–Dorey–Sasaki, hep-th/9304065 (`corrigan1993`);
  - MacKay, hep-th/9711148 (`mackay1997`);
  - MacKay–Watts, hep-th/9411169 (`mackay_watts1995`);
  - Gandenberger–MacKay–Watts, hep-th/9509007 (`gmw1996`);
  - Takács, hep-th/9702196 (`takacs1997b`).

  If a source cannot be read, mark every citation of it "unclear"; do not reconstruct what it probably says.
- To find an object: `grep -rn '{#<id>}' part*/ appendices/ outlook/ *.qmd`.

## Evidence rule

For each item, do one independent computation: a derivation written out, or a script of your own written from the book's definitions. You may run the book's scripts for comparison, but they are not evidence. A verdict without its own evidence counts as "unclear". `briefs/referee_defects_38_40_report.md` shows the expected depth.

You may reuse the book's representation matrices of $U_q(e_6^{(2)})$ on the $\mathbf{27}$ (the `.npy` files). First check yourself that they satisfy the defining relations: the Serre relations, $K e K^{-1}$ and $[e_i,f_j]$, on all six nodes including node 0. Solve for $\check R$ yourself from the intertwining equations. For large tensor products restrict the unknowns to weight-preserving entries. Never use $\omega$ values with short decimals, because rational $\omega$ is a root of unity. Use $\sqrt7$, $e$ or similar.

## Items (most important first)

1. **`prp-f4-breather`, the 27 breather (particle 2).**
   - Build $S$ on $\mathbf{27}\otimes\mathbf{27}$ yourself.
   - Find the singlet channel at $t=T-1$ and form the breather. Note that the singlet is a quotient in the in-ordering: there is an invariant covector, not an invariant vector.
   - Compute $S_{\mathcal B\mathcal B}$ by fusion and compare with the expanded CDS $S_{22}$ at $H_b=2T/(\omega+\tfrac12)$, and with the other $S_{ab}$ as controls, at two couplings and several complex rapidities.
   - Check whether the result depends on the sign of $q$.
   - Is [Numerical] the right label?
2. **`prp-f4-breather`, the other species.**
   - Build the $\mathbf{79}$ and $\mathbf{378}$ as images of the residues at $3\omega+\tfrac12$ and $\omega$.
   - Find their singlets yourself, and confirm the positions $T-\tfrac12$ (with a second at $T-1$) and $T-1$.
   - Compute at least $S_{11}$ and $S_{12}$, and if feasible $S_{14}$ or $S_{44}$, and compare with CDS.
   - Is computing $S_{\mathcal B_a\mathcal B_b}$ as a product over the constituents of $\mathcal B_b$ justified? Do this by a short derivation from the Yang–Baxter equation at the bound-state pole, or by a direct check on a small case.
   - Is the scope stated correctly, given that $S_{33}$ is untested and the $Z\otimes Z$ singlet is assumed? Do the sentences "all four particles", "the four CDS particles" and "particles 2, 1, 4 and 3" elsewhere in the book overclaim?
3. **Masses and labels** (`eq-f4-two-h`, `eq-f4-breather-labels`).
   - Derive the soliton masses from the fusion angles ($U$ at $3\omega+\tfrac12$, $Y$ at $\omega$, $Z=UU$ at $\omega+\tfrac12$).
   - Derive the breather masses, and check that the ratios equal CDS's $m_a$ at $(H,H')=(H_b,H_s)$ exactly in $\omega$.
   - Check that the soliton masses equal $m_1,m_2,m_3$ at the exchanged parameters.
   - Is $Z=\mathbf{3732}$ the right dimension and the right fusion?
   - Check the MacKay paragraph:
     - quote hep-th/9711148 eq. (3) and his $\lambda$ exactly;
     - check $h\lambda=2T$ at $\beta_r^2=-\beta^2$ with $h=12$ and $h^\vee=9$;
     - check whether assigning $|\alpha|^2=2$ to $V,Y$ and $|\alpha|^2=1$ to $U,Z$ matches the $f_4$ root lengths of the nodes these species belong to.
4. **The lifts** (`sec-soliton-masses-one-loop`).
   - Re-derive the constraints $\gamma\in\mathbb Z$, $\gamma'\in\tfrac12+\mathbb Z$, $d\in\tfrac12+\mathbb Z$ and $d=\tfrac32+3k$.
   - Re-derive the two linear conditions from the one-loop masses of ch. 20 with $1/\omega=\beta^2/4\pi$. Check that ch. 20 really gives $H_s=12+3\beta^2/4\pi$ in the book's normalisation.
   - Is "we take $j=0$" a choice that the chapter presents honestly? Do other $j$ give the same breathers, or different ones? Check at least $j=\pm1$ against CDS $S_{22}$, or argue.
   - Check the coupling map $1/\omega=\beta^2/4\pi$ against `eq-q-physical`.
5. **The amplitude** (`sec-f4-amplitude`).
   - Check unitarity, pole orders and residue ranks at two couplings.
   - Check the CDD factor $Z$ and its identity $Z(\theta+i\pi/3)Z(\theta-i\pi/3)=Z(\theta)$.
   - Check the self-fusion bootstrap $\mathbf{27}+\mathbf{27}\to\mathbf{27}$ at $2\pi/3$ of the lifted amplitude directly, not via the minimal one.
   - Compute the crossing factor of the lifted amplitude directly. The chapter infers $+1$.
   - Check the claim that a scan over 12th roots of unity times $q^{-l}$, $l\le30$, finds no further R-matrix poles. Do a coarser scan of your own.
6. **Perturbation theory** (the three bullets in `sec-f4-breather`, `f4tree.py`).
   - From the $f_4^{(1)}$ Lagrangian, check that the tree amplitude of particle $a$ is the first-order term of CDS $S_{aa}$ with $B=\beta^2/4\pi$, in the book's normalisation. Check the calibration on sinh-Gordon.
   - Check that $B=-1/(\omega+\tfrac12)$ equals $B(\beta/\sqrt2)$ of `tbl-floating-h` exactly under $\beta^2\to-\beta^2$.
   - Does "fixes the coupling dependence of the CDS S-matrix completely" overstate what is shown?
7. **The minimal amplitude** (`sec-f4-minimal`).
   - Check the weak-coupling ratio $\tfrac23$ of $\log S_{\mathcal B\mathcal B}$ to CDS $\log S_{11}$.
   - Check $\delta H/B_{\rm tree}=3$ (and 1 for $c_3^{(1)}$).
   - Check the factor 1.5 in the one-loop shifts and $1/\omega=\beta^2/8\pi$.
   - Is "excluded at one loop" justified?
8. **Prior art and novelty.**
   - The Notes and the Appendix E item call new: the amplitude, the breather identification, the reading of $H'$ as the solitons' floating Coxeter number, and the exclusion of the minimal amplitude.
   - Search the literature on $f_4^{(1)}$ and $U_q(e_6^{(2)})$ soliton S-matrices and the meaning of the CDS pair $(H,H')$. Include:
     - Gandenberger's thesis and papers;
     - MacKay and collaborators;
     - Takács;
     - Oota's work on the q-deformed Coxeter element and non-simply-laced S-matrices (1997–98);
     - Fring–Korff–Schulz and Dorey's work on non-simply-laced S-matrices;
     - Kashiwara–Kim–Oh–Park on twisted quantum affine algebras, if relevant.
   - Quote the closest prior statement for each novelty claim, or say that none was found.
9. **Citations.**
   - Does gmw1996 (hep-th/9509007) construct the $\mathbf{27}$ R-matrix of $U_q(e_6^{(2)})$, as the Notes say? Its title concerns $b_n^{(1)}$. If not, who did?
   - Do CDS define $H$ and $H'$ as the chapter says?
   - Is MacKay [-@mackay1997, eq. (3)] quoted correctly?
   - Does Takács's $g_2^{(1)}$ paper give $H_b=6T/(T+1)$ and the $\mathbf8+\mathbf8\to\mathbf{29}$ fusion at $t=\omega$?
10. **Consistency across the book.** Check every sentence found by the grep in "Context" against the chapter as it now stands, including the H10 row and text in ch. 45, the outlook, ch. 14, 20 and 23, and Appendix E. Flag any that still describe $f_4^{(1)}$ as excluded or only partly identified, or that claim more than item 2 supports.

## Report format

- Header: the date, your model, and the commit reviewed (`ac6391f`).
- One section per item. Each gives a verdict (correct / wrong / unclear), your computation and its output, and for errors replacement text with file and line. Say whether the label is justified.
- A section listing the claims you did not check, and why.
- A section of other observations, each labelled as unverified.
- Copy your scripts' paths (under `referee_scratch/f4_breathers/`) into the report.
