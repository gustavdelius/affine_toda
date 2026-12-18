# Paper outline and handover: the $f_4^{(1)}$ soliton S-matrix

Outline and handover brief · 17 December 2026 · Claude (Opus 5.5) · for the editor and for the agent who writes the paper

This brief turns chapter 27 (`part6-soliton-smatrices/27-f4-solitons.qmd`), as rewritten in PR #80 on branch `claude/f4-particle2`, into a standalone paper. The chapter is not independently refereed, and every result in it is [Numerical]. It can be given as it stands to a fresh agent; the handover section says where things are and what to do first. The checklist at the end lists what must be settled before a draft is circulated.

## Handover for the writing agent

**State on 18 December 2026.** The decisions below are taken. The paper repository `~/Git/f4-toda-solitons` (private, `gustavdelius/f4-toda-solitons`) holds a complete LaTeX draft (23 pages): every section and appendix is written, with four matplotlib figures and two TikZ figures. Remaining `\todo`s: authors and repository URL only. Closed on 18 December:

- **Sine-Gordon.** With one zero, $F=c\,f$ is the Zamolodchikov soliton amplitude, against its integral representation, to $5\times10^{-10}$ (`sine_gordon.py`).
- **Lift uniqueness without a window** (`lifts_moments.py`). The large-$\theta$ expansion of the blocks turns equality of block products into polynomial "moment" equations in $(d,\gamma,\gamma',s)$. Gröbner bases show the only solutions with $d\in\frac32+3\mathbb Z$, $\gamma\in\mathbb Z$, $\gamma'\in\frac12+\mathbb Z$ are the relabellings $(\frac32+6j,j,\frac12+3j)$, $s=j+\frac12$, of $S_{22}$; nothing for $H\to18$. It assumes $T/H$ affine in $\omega$. The paper's proposition is now a proof; the 5043-lift scan is kept as a second check.
- **The $\mathbf{3732}$.** The residue of $S_{UU}$ at $t=\omega+\frac12$ is a simple pole of rank 3732 (`breathers27.py Z`, 40 min, 1 GB; gap $3\times10^{-4}$ to $3\times10^{-10}$).
- **Run at $\omega=e$.** All breather checks pass (`out/breathers27_e.txt`).
- **Coweight statement.** Rewritten from MacKay–Watts (Nucl. Phys. B 441), who say the classical charges "do not fill the fundamental representations"; the claim that the charges lie in a Weyl orbit is no longer made for $f_4$.
- **Breather scalars.** Decided: the paper relies on the numerics for the bound-state breathers; a closed form by fusion is listed as open.
- **Prior art.** INSPIRE citations of MacKay hep-th/9711148, GMW hep-th/9509007, Takács hep-th/9702196, Gandenberger–MacKay hep-th/9506169 and of CDS since 2000: no f4 soliton S-matrix. New citations: Dahiya–Mukhin arXiv:2503.12716 (J. Math. Phys. 66 (2025) 051703), whose introduction says "our formula in the case of E(2)6 is new" for the R-matrix of the first fundamental representation (the 27), not yet compared entry by entry; Kneipp hep-th/9909128 (semiclassical soliton S-matrices of all theories); Fabri–Polvara arXiv:2411.15080 (one-loop check of the non-simply-laced particle S-matrices with shifted masses). Not checked individually: Gandenberger's thesis, Oota, Fring–Korff–Schulz (real coupling); Frenkel–Hernandez–Reshetikhin arXiv:2110.14600 is on folded Bethe ansatz, not S-matrices.

Check scripts, all written from the paper's definitions and all PASS:

- `second_difference.py`, `lifts_scan.py`, `minimal_amplitude.py`, `masses.py` (as before).
- `rep27.py`, `rmatrix27.py`: the $\mathbf{27}$ (also irreducible under $U_q(C_4)$) and its R-matrix; poles $q^{-2},q^{-8},-q^{-6},-q^{-12}$ with ranks 378, 27, 79, 1 at the physical $q$.
- `amplitude27.py`: unitarity, residue ranks, crossing point $-q^{-12}$ with crossing factor $+1$ computed directly, self-fusion, and the brute-force $\mathcal B_V\mathcal B_V$, for the lifted and the minimal zeros.
- `breathers27.py`: the $\mathbf{79}$ and $\mathbf{378}$ singlets ($U\otimes U$ has invariants at $x(T)$, the crossing point, and $x(T-\frac12)$; $Y\otimes Y$ only at $x(T)$), and the twelve breather amplitudes. Moving the spectator through the bound states by fusion, instead of on $\mathbf{27}^{\otimes5}$, keeps it under 2 GB locally.
- `perturbative.py`: tree and one-loop from the Lagrangian; $\delta H/B_{\rm tree}=3$ for $f_4^{(1)}$ and $1$ for $c_3^{(1)}$; the minimal breather needs $1/\omega=\beta^2/8\pi$ and shifts the ratios 1.5 times too much.
- `arithmetic.py`: exact checks of the gradation, self-fusion, one-loop lifts, $B$, MacKay's relations, the $g_2^{(1)}$ comparison, the GMW graph and the Weyl orbit.

**Prior art found on 17 December.** MacKay (hep-th/9711148) predicted the split. His Lie-duality relation, eq. (2), with the conjectured $B=\epsilon/(1+\epsilon/2)$, gives $1/H(\epsilon)+1/H(\epsilon')=1/6$ identically, with $H(\epsilon)=H_b$ and $H(\epsilon')=H_s$ at imaginary coupling. His breather-mass conjecture, eq. (3), has $h\lambda=2T$ and gives $s=|\alpha|^2/2$. He also noted for $g_2$ that the heavy and light species exchange. The paper's abstract, introduction and §8 now credit him: the $f_4^{(1)}$ S-matrix realises his scheme exactly. Takács's $\xi$ (hep-th/9702196, eq. (4.3)) is the gradation formula with $h=6$, $h^\vee=4$; his eq. (4.2) prints $4\pi^2h/\beta^2$, inconsistent with (4.3) and (4.4), apparently a misprint for $4\pi h/\beta^2$.

The results the paper draws on are in the book (PR #80, merged):

| Result | Where in the book | Check script |
|---|---|---|
| The $\mathbf{27}$ R-matrix of $U_q(e_6^{(2)})$ and its poles | `sec-sm-f4-representation-r-matrix` | `code/rmatrix/smatrix/e6tw.py`, `e6R.py`, `f4rescan.py` |
| The gradation, the lifts and the one-loop soliton masses | `sec-soliton-masses-one-loop`, `eq-f4-zeros` | — (arithmetic in the text) |
| The amplitude and $H_s$, $H_b$ | `sec-f4-amplitude`, `eq-f4-two-h` | `f4lifted.py`, `f4tree.py`, `f4sol.py`, `f4boot.py` |
| The four breathers are CDS particles 2, 1, 4, 3 (twelve of sixteen $S_{ab}$) | `sec-f4-breather`, `prp-f4-breather` | `f4breathers.py` (5 GB, run on Viking), `f4lifted.py` |
| The breathers alone fix the lifts | `sec-f4-lifts-from-breathers`, `prp-f4-lifts-from-breathers`, `eq-f4-second-difference` | `f4lifts_from_breathers.py` (about 7 minutes) |
| The minimal amplitude is excluded | `sec-f4-minimal` | `f4order.py`, `oneloop_ratio.py`, `direct_lagrangian.py` |
| The one-loop soliton masses | `sec-one-loop-masses-folded` (chapter 20) | `code/oneloop/analysis.py`, `summary.py` |

All scripts above are in `code/rmatrix/smatrix/` unless a path is given; `code/rmatrix/README.md` says which must run first.

**Read first.**

- `AGENTS.md`, above all Rule 1 (verify before you edit) and the conventions and traps. The sign of $q$, the twisted-algebra root lengths and the coproduct convention all matter here.
- Chapter 27 in full.
- Chapter 22: `sec-amplitude-and-gradation`, `sec-scalar-factor`, `sec-integer-lifts`, `sec-breather-test`.
- Chapter 21: the derivation of the gradation from the spins of the non-local charges.
- Chapter 14: `sec-floating-coxeter`, `tbl-floating-h`, `sec-nsl-duality`.
- Chapter 20: `sec-one-loop-masses-folded`.
- The prior-art report `briefs/soliton_smatrix_prior_art_report.md` (§4.2 on the $\mathbf{27}$) and the referee report `briefs/referee_f4_breathers_report.md`.
- Codex's research notes, which are not evidence and not prior art: `briefs/soliton_bootstrap.md` §§2–3, `briefs/soliton_bootstrap/breathers.md`, `briefs/soliton_bootstrap/first.md`. They contain an independent scalar derivation of all sixteen breather amplitudes, which may be worth reproducing for §7 of the paper.
- Sources: Corrigan–Dorey–Sasaki hep-th/9304065, Gandenberger–MacKay–Watts hep-th/9509007, MacKay hep-th/9711148, Takács hep-th/9702196. The editor's Zotero storage has PDFs of most cited papers.

**First steps.**

1. Ask the editor the four decisions below, and where the paper should live. Do not create a paper directory before that.
2. Reproduce `f4lifts_from_breathers.py` and the scalar derivation of §7 yourself, from the definitions, before writing about them.
3. Draft §1, §5 and §7 first: the pedagogical opening, the cautionary tale and the main result. The other sections are mostly translation from the book.

**Rules that apply to the paper too.**

- Write from the book's definitions and the sources, not from memory.
- Never cite `briefs/`, referee reports or "the referee".
- Quote every source line you rely on.
- Every formula the paper claims needs a check script that prints PASS or FAIL.
- Do not spawn subagents.
- Commit or push only when asked.

## Working title and pitch

**Title options**

1. *Solitons and breathers float apart: the soliton S-matrix of $f_4^{(1)}$ affine Toda theory*
2. *Two floating Coxeter numbers in one bootstrap: the $f_4^{(1)}$ Toda solitons*
3. *The $f_4^{(1)}$ soliton S-matrix and the meaning of $H'$*

**Pitch in three sentences.** The lightest soliton of imaginary-coupling $f_4^{(1)}$ Toda theory is a $\mathbf{27}$ of $U_q(e_6^{(2)})$. Its S-matrix, its bound states $\mathbf{79}$, $\mathbf{378}$ and $\mathbf{3732}$, and their breathers close into a bootstrap whose neutral sector is exactly the Corrigan–Dorey–Sasaki (CDS) particle S-matrix. The solitons float with one Coxeter number and the breathers with another, and these are the two parameters $H'$ and $H$ that CDS introduced only as a parametrisation, with $1/H+1/H'=1/6$.

**Target journal.** SciPost Physics, or J. Phys. A. Both accept a pedagogical opening. About 30 pages with appendices.

**Two audiences.** Experts need the new results in the first two pages and a clean list of what is checked. Newcomers need to see the bootstrap work once in a simple case before f₄. Each technical section therefore opens with one paragraph saying what it does in plain terms. Two boxes explain CDD factors and the breather test.

## Draft abstract

> In affine Toda field theory with imaginary coupling, solitons carry representations of a quantum affine algebra and scatter with an R-matrix times a scalar factor. For the non-simply-laced theory $f_4^{(1)}$ we know of no earlier proposal for the soliton S-matrix. We construct one on the $\mathbf{27}$ of $U_q(e_6^{(2)})$. The axioms of unitarity, crossing and bootstrap closure leave a discrete ambiguity in the scalar factor, and we show that the simplest choice, which satisfies all of them, contradicts one-loop perturbation theory. The correct choice is fixed by the one-loop soliton masses. With it, the lowest breathers of the $\mathbf{27}$ and of its bound states $\mathbf{79}$, $\mathbf{378}$ and $\mathbf{3732}$ have the masses of the four particles of the conjectured $f_4^{(1)}$ S-matrix of Corrigan, Dorey and Sasaki, and scatter as those particles in every amplitude we have computed, with no free parameter. The solitons and the breathers then have different floating Coxeter numbers, $H_s$ and $H_b$, with $1/H_s+1/H_b=1/6$. This gives a physical meaning to the second parameter $H'$ of the particle S-matrix, and fixes its coupling dependence to all orders.

The last sentence needs care. The breathers fix $B(\beta)$ at imaginary coupling. The real-coupling statement is a continuation.

## Section plan

### 1. Introduction: the bootstrap in one page (3 pp.)

- **Sine-Gordon as the model.** The soliton–antisoliton amplitude has a tower of poles in the singlet channel. These are the breathers, and the lowest breather is the particle of the Lagrangian. Its S-matrix follows from the soliton S-matrix with no further input. One figure (Fig. 1) and three formulas.
- **The aim in general.** For every affine Toda theory at imaginary coupling, find the soliton S-matrix whose breathers are the particles. This was done for $a_n^{(1)}$ (Hollowood), the rank-two non-simply-laced cases (Gandenberger, MacKay, Watts) and $g_2^{(1)}$, $d_4^{(3)}$ (Takács). For $f_4^{(1)}$ it was not.
- **Floating masses.** In non-simply-laced theories the particle mass ratios depend on the coupling through a floating Coxeter number $H$. For $f_4^{(1)}$ CDS needed a second number $H'$, with $1/H+1/H'=1/6$, and gave it no interpretation.
- **Results.** A bullet list:
  - the amplitude;
  - the trap of the minimal amplitude;
  - the breather identification, with the surprise that the lightest soliton gives particle 2;
  - $H_s$ and $H_b$, and $H'=H_s$;
  - the all-orders $B(\beta)$.
- **Why it was missing.** One paragraph:
  - the programme stopped in 1997;
  - the $\mathbf{27}$ is indecomposable under $F_4$;
  - every earlier test compared solitons and breathers at one $H$;
  - the breather computation needs $\mathbf{27}^{\otimes5}$.

### 2. The $f_4^{(1)}$ theory and its particle S-matrix (3 pp.)

- The Lagrangian, the affine root data and the classical masses. The dual pair $f_4^{(1)}\leftrightarrow e_6^{(2)}$ (Fig. 2, the two Dynkin diagrams).
- The CDS S-matrix in the block notation $(x)$, $\{x\}$, with $H=12+3B$. Give the expanded list in Appendix C.
- Floating Coxeter numbers: $H$ interpolates between $h=12$ and the dual end $18$. Duality $B\to2-B$.
- **For newcomers.** What a block is, and why a pole whose position depends on $B$ is a bound state whose mass floats.

### 3. Solitons and their symmetry (4 pp.)

- Imaginary coupling, vacua on the co-weight lattice and topological charges. The 24 charges of the lightest soliton are the Weyl orbit of $\omega_1^\vee$.
- Non-local charges generate $U_q(e_6^{(2)})$ (Bernard–LeClair), with the physical $q=-e^{-i\pi\omega}$ and $\omega=4\pi/\beta^2-1$.
- **The multiplet.** The $\mathbf{27}=\mathbf{26}\oplus\mathbf1$ is indecomposable under $U_q(f_4)$. Three facts force the singlet: topology, folding from the $\mathbf{27}$ of $e_6^{(1)}$, and closure under $e_0$.
- **The R-matrix.** Under $F_4$, $\mathbf{27}\otimes\mathbf{27}$ contains the $\mathbf{26}$ three times and the singlet twice, so $\check R$ has a $3\times3$ and a $2\times2$ block. Under $C_4$ the product is multiplicity-free, and the tensor-product graph of Gandenberger–MacKay–Watts applies after correcting one node.
  - **Table 1.** The poles $q^{-2}$, $q^{-8}$, $-q^{-6}$ and $-q^{-12}$, with ranks 378, 27, 79 and 1.
- The gradation $2T=4\pi h/\beta^2-h^\vee$ and the rapidity variable $t=T\theta/i\pi$.

### 4. The scalar factor and what the axioms leave open (3 pp.)

- $S=c\,f\,\check R$, with $c$ vanishing at the R-matrix poles and $f$ a Gamma-function product. Unitarity and crossing are built in.
- **Integer lifts.** Each zero $a_j$ is fixed only modulo 1. Shifting one is a finite CDD factor.
- Self-fusion $\mathbf{27}+\mathbf{27}\to\mathbf{27}$ at exactly $2\pi/3$ forces $T=6\omega+\tfrac32+3k$.
- **Box: CDD factors.** A CDD factor is a unitary, crossing-symmetric factor that moves poles. Here it changes masses at order $\beta^2$.

### 5. A cautionary tale: the minimal amplitude (2–3 pp.)

The pedagogical centre of the paper.

- The minimal lifts give an amplitude that is unitary, crossing symmetric, has the right residue ranks and passes the self-fusion bootstrap.
- Its lowest breather has the fusion poles of CDS particle 1, but the wrong coupling-dependent blocks: $H-12=\tfrac92B$ instead of $3B$.
- The tree amplitude and one-loop masses of the Lagrangian give $\delta H/B_{\rm tree}=3$. The minimal amplitude is excluded.
- **Lesson.** The axioms fix an S-matrix only up to CDD factors. Dynamics must choose.
- **How the earlier analysis went wrong.** Every earlier comparison, including the book's own, put the breathers at the solitons' Coxeter number. Particle 1 then has no match.

### 6. Fixing the lifts (2–3 pp.)

**Recommended order of argument.** Present two independent determinations.

1. **By the breathers.** The lowest breather of the $\mathbf{27}$ has the amplitude $F(t)F(t+T-1)/(F(t+1)F(t+T))=\prod_{a}P(a)/P(a+1)$, a finite block product. Done in `code/rmatrix/smatrix/f4lifts_from_breathers.py` (17 December):
   - The product was compared exactly with all ten expanded CDS amplitudes, at every $H=2T/(\omega+s)$ that could match.
   - The scan covered $T=6\omega+d$ with $d\in\{-\tfrac32,\tfrac32,\tfrac92\}$ and lifts in a window of $\pm8$, 867 choices.
   - It found exactly one match: $d=\tfrac32$, zeros at $\omega$ and $3\omega+\tfrac12$, target $S_{22}$, $H=2T/(\omega+\tfrac12)$.
   - The minimal lifts match nothing at any $H$.

   The breathers cannot fix the integer shift $\omega\to\omega+j$, which only relabels the coupling. The gradation formula of chapter 21, $2T=4\pi h/\beta^2-h^\vee=12\omega+3$, fixes $j=0$.
2. **By the one-loop soliton masses.** These come from the folded $e_6^{(1)}$ solitons, with Jordan blocks counted with algebraic multiplicity. They give $H_s=12+3\beta^2/4\pi$ and the same lifts.

The two determinations agreeing makes the result independent of either input alone. The book uses only the second. The one-loop method is new and long, so summarise it here and either cite the book or write it up as a companion paper (decision 2 below).

The result is $T=6\omega+\tfrac32$, with zeros at $\omega$, $3\omega+\tfrac12$, $4\omega+1$ and $T$. It differs from the minimal amplitude by the finite CDD factor $Z$, with $Z(\theta+i\pi/3)\,Z(\theta-i\pi/3)=Z(\theta)$.

### 7. The bootstrap closes: breathers are particles (5 pp.)

The main result.

- **The family of bound states.**
  - $U=\mathbf{79}$ at $t=3\omega+\tfrac12$ and $Y=\mathbf{378}$ at $t=\omega$, both from $V\otimes V$;
  - $Z=\mathbf{3732}$ from $U\otimes U$ at $t=\omega+\tfrac12$.

  **Fig. 5**, the centrepiece, shows this as a tree with each multiplet's breather arrow.
- **Singlets.** The first singlet sits at $T-1$ for $V$ and $Y$, and at $T-\tfrac12$ for $U$ and $Z$. The breather mass is $2M\sin(\pi s/2T)$, so $s=1$ for long-root species and $s=\tfrac12$ for short-root species. This is MacKay's conjectured soliton–particle mass relation.
- **The identification.** $\mathcal B_U$, $\mathcal B_V$, $\mathcal B_Z$ and $\mathcal B_Y$ are CDS particles 1, 2, 3 and 4.
  - **The surprise.** The lightest soliton's breather is particle 2. The lightest particle is the breather of the $\mathbf{79}$.
- **Analytic derivation, recommended as the main text.** For the $\mathbf{27}$ the breather amplitude is a second difference of the scalar factor,
  $$
  \frac{F(t)\,F(t+T-1)}{F(t+1)\,F(t+T)}=\prod_{a}\frac{P(a)}{P(a+1)}=S_{22}^{\rm CDS}\big|_{H=H_b}.
  $$
  This takes half a page and shows newcomers the whole mechanism. It follows `briefs/soliton_bootstrap/breathers.md`, which must be re-derived before use.
- **Numerical confirmation.** Twelve of the sixteen $S_{ab}$ are brute-force matrix computations on $\mathbf{27}^{\otimes3}$ and $\mathbf{27}^{\otimes5}$. They agree to $3\times10^{-10}$ at $\omega=\sqrt7$ and $e$. No other CDS amplitude comes within 0.04.
- **Box: the breather test.** Pass a spectator through the constituents, project on the singlet, and read off a scalar.
- **Checks against perturbation theory.**
  - At tree level, every particle's Born term matches with $B=\beta^2/4\pi$.
  - At one loop, $H_b=12-3\beta^2/4\pi$.
  - To all orders, $B=-1/(\omega+\tfrac12)$ is the conjectured $B(\beta/\sqrt2)$ continued to imaginary coupling.

### 8. Two floating Coxeter numbers (2–3 pp.)

- The soliton fusions float with $H_s=2T/\omega$ and the breathers with $H_b=2T/(\omega+\tfrac12)$, with $1/H_s+1/H_b=1/6$. These are exactly CDS's $H'$ and $H$, so CDS's parametrisation is physical.
- The soliton masses are CDS's masses with $H$ and $H'$ exchanged.
- **Fig. 3.** $H_s$ and $H_b$ against $\beta^2$, splitting from 12 in opposite directions.
- **Comparison with $g_2^{(1)}$.** Takács's amplitude shows the same split, with $H_s=2T/\omega$ and $H_b=6T/(T+1)$. In $c_n^{(1)}$, $a_{2n-1}^{(2)}$ and $e_6^{(2)}$ the solitons and breathers share one $H$. Both $g_2$ and $f_4$ are their own Lie duals, and the Lie-duality rule of `sec-one-loop-masses-folded` then predicts the split. Before stating this as the general reason, check $c_2\simeq b_2$, which is also its own Lie dual.
- **Optional remark.** A graded Coxeter translation gives $1/H_b=a+c$ and $1/H_s=a+ec$ (`briefs/soliton_bootstrap.md` §2). Include it only if it can be stated and checked in a page; otherwise leave it to the outlook.

### 9. Discussion and open problems (2 pp.)

- What is checked and what is assumed, as a table:

  | Item | Status |
  |---|---|
  | R-matrix | numerical, residual $10^{-12}$ |
  | Amplitude | |
  | Twelve breather amplitudes | numerical at two couplings |
  | $S_{33}$ | open |
  | Crossing of the lifted amplitude | inferred |
  | Choice $j=0$ | chosen |

- **Open problems.**
  - $S_{33}$ and the $\mathbf{3732}$ singlet.
  - Closed forms for the $\mathbf{79}$, $\mathbf{378}$ and $\mathbf{3732}$ amplitudes.
  - Higher-order poles: the fifth-order $ZZ$ poles and Coleman–Thun diagrams.
  - RSOS restriction and unitarity.
  - Lifts from the bootstrap alone.
- **Outlook.** Langlands duality for quantum affine algebras: the interpolating $(q,t)$-characters of Frenkel and Hernandez, and the folded integrable models of Frenkel, Hernandez and Reshetikhin. $H_s$ and $H_b$ may be the physical counterpart. This is a question for the paper, not a claim.

### Appendices (8–10 pp.)

- **A. Conventions and a dictionary.**
  - Root lengths and $\beta$ normalisations.
  - The sign of $q$.
  - Twisted-algebra conventions: $\beta^2_{\rm lit}=\beta^2/k$.
  - The coproduct, which is opposite to Bernard–LeClair's.
  - A clash table for CDS, Gandenberger–MacKay–Watts and Takács. AGENTS.md lists the traps.
- **B. The $\mathbf{27}$ of $U_q(e_6^{(2)})$.** The $f_4$ generators, $e_0$ and $f_0$, and the highest-weight vectors used for the $3\times3$ and $2\times2$ blocks. Include the $C_4$ tensor-product graph with the corrected node $V_{\lambda_1+\lambda_3}$ and the rank check.
- **C. The CDS S-matrix.** The expanded list, with the misprint in the compact form of $S_{33}$ in CDS eq. (4.6): "$H/2+11$" should be "$H/2+1$". Quote the source line exactly and verify it first.
- **D. Numerical methods.** The breather projection on $\mathbf{27}^{\otimes5}$ (about $1.4\times10^7$ dimensions), its cost, the generic couplings, and the cluster runs.
- **E. Code.** A pointer to the repository scripts, with the list in `code/rmatrix/README.md`.

## Figures

1. **Sine-Gordon breathers.** Soliton–antisoliton poles in the physical strip, and the breather tower.
2. **Dynkin diagrams.** $f_4^{(1)}$ and $e_6^{(2)}$ side by side, with Kac labels and the affine node marked.
3. **Two Coxeter numbers.** $H_s$, $H_b$ and the CDS range against $\beta^2$, at imaginary and real coupling.
4. **The pole map.** The $\mathbf{27}\times\mathbf{27}$ amplitude in the strip $0<t<T$: R-matrix poles with ranks, Gamma towers and the breather tower at $T-1, T-2,\dots$. Minimal and lifted amplitudes side by side.
5. **The bootstrap tree.** $\mathbf{27}\to\mathbf{79},\mathbf{378}$, then $\mathbf{79}\to\mathbf{3732}$, each multiplet with its breather arrow to a CDS particle.
6. **Masses.** The four soliton masses and four breather masses against $\beta^2$, crossing at $\beta=0$.

Follow `briefs/figures_for_the_book.md` for style. Paper figures need their own scripts.

## Decisions for the editor

**Taken on 17 December 2026.**

1. Scope: $f_4^{(1)}$ alone, with $c_3^{(1)}$ as the calibration case in one paragraph.
2. One-loop masses: a companion paper, *Jordan blocks and the one-loop masses of affine Toda solitons*. The $f_4^{(1)}$ paper is drafted now and cites it as forthcoming. Its §6 therefore leads with the breathers-only determination of the lifts.
3. Core of §7: the second-difference derivation in the text, with the matrix numerics as confirmation.
4. The paper does not cite the book. Its check scripts are therefore self-contained, written from the paper's own definitions.
5. The paper lives in a private GitHub repository, `gustavdelius/f4-toda-solitons`, checked out at `~/Git/f4-toda-solitons`, in LaTeX.

The options as they were put:

1. **Scope.** Recommended: $f_4^{(1)}$ alone, with $c_3^{(1)}$ as the calibration case in one paragraph. The spinor results for $c_n^{(1)}$, $a_{2n-1}^{(2)}$ and the $\mathbf{26}$ of $e_6^{(2)}$ have rank-two precedents and the Vernier–Jacobsen–Saleur lattice comparison. They fit better in a second paper on the spinor series.
2. **The one-loop soliton masses.** Either summarise them and cite the book, or write a companion paper first: *Jordan blocks and the one-loop masses of affine Toda solitons*. That paper would resolve the MacKay–Watts versus Delius–Grisaru disagreement for $c_n^{(1)}$, which is a result in its own right. If the bootstrap determination of the lifts (§6, item 1) holds up, the $f_4^{(1)}$ paper does not depend on it.
3. **Analytic versus numerical core.** Recommended: the second-difference derivation in the text, with the brute-force matrix numerics as confirmation. The scalar derivation assumes the singlet contraction gives a scalar times the identity. The numerics test that assumption.
4. **Authorship and the book.** How to cite the book, and whether the paper's scripts live in this repository or a separate one.
5. **Where the paper lives.** A subdirectory of this repository (for example `papers/f4-solitons/`, LaTeX or Quarto) or a separate repository.

## Before a draft is circulated

- [x] **Book.** The breathers-only determination of the lifts is in chapter 27 (`prp-f4-lifts-from-breathers`), with chapters 20, 22, 23, 45 and Appendix E in line.
- [ ] **Referee pass on PR #80** (`briefs/referee_f4_breathers.md`). Codex's report (`briefs/referee_f4_breathers_report.md`, 17 December) verified only the algebra of $H_s$, $H_b$ and the self-fusion angle. Every other item is "unclear" because it did no independent computation. A second pass is needed, with enough time and memory to rebuild the $\mathbf{27}$ intertwiner, and it should cover `prp-f4-lifts-from-breathers` too. Two of its points apply here already:
  - "the four CDS particles" overstates twelve checked amplitudes;
  - other values of $j$ change the singlet masses, so $j=0$ must be justified.
- [ ] **$S_{33}$.** Compute the $\mathbf{3732}\otimes\mathbf{3732}$ singlet or test $S_{33}$ by the scalar route.
- [x] **Crossing.** The crossing factor of the lifted amplitude is $+1$, computed directly in the paper's `amplitude27.py` (3).
- [x] **The choice $j=0$.** Other $j$ pass the breather test: they are the same amplitude with $\omega\to\omega+j$. The gradation formula of chapter 21 gives $T=6\omega+\tfrac32$ exactly, so $j=0$. Chapter 27 now says so.
- [x] **Lift uniqueness.** Derived from the breathers alone in `code/rmatrix/smatrix/f4lifts_from_breathers.py`, exactly within a window of $\pm8$, and reproduced independently in the paper repository's `code/lifts_scan.py` within $\pm20$. The second-difference identity is now proved analytically (paper, Lemma 1 and Proposition 2). Window-free since 18 December (`lifts_moments.py`, Gröbner bases).
- [x] **Prior art.** Done 18 December (see the state above). MacKay hep-th/9711148 predicts the $H_s$/$H_b$ split and the breather masses; the paper credits him (see the state above). Search further, beyond the Codex prior-art report (`briefs/soliton_smatrix_prior_art_report.md`):
  - Gandenberger's 1996 Cambridge PhD thesis;
  - Oota's q-deformed Coxeter element;
  - Fring–Korff–Schulz;
  - Frenkel–Hernandez (arXiv:0902.0447);
  - Frenkel–Hernandez–Reshetikhin (arXiv:2110.14600);
  - INSPIRE citations of CDS since 2000.
- [ ] **Source quotations.** Quote CDS (4.2) and (4.6) and Gandenberger–MacKay–Watts §4.4 exactly, from the papers. CDS done: the page image shows "$[H/2+11]_{1/2}$" printed on the line, not as a superscript, so it is a genuine misprint, and the paper's `second_difference.py` (4) confirms $+1$. Gandenberger–MacKay–Watts §4.4: the journal printing (Nucl. Phys. B 465, p. 337) has the correct node $V_{\lambda_1+\lambda_3}$, and the paper's `arithmetic.py` (8) checks the dimensions and ranks.
- [ ] **Appendix D.** Record the two misprints in the book in the same change: the Gandenberger–MacKay–Watts §4.4 node and CDS (4.6).
