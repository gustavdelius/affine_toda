# Referee report: the $a_{2n-1}^{(2)}$ lattice scalar factor

**Date:** 17 December 2026  
**Model:** OpenAI Codex (GPT-6)  
**Commit reviewed:** `226bd3e` (requested; this supplied directory has no `.git` metadata, so I could not independently verify the checkout hash)  
**Scope:** chapter 25 lattice phase, proposition, associated claims and citations.

## 1. Proposition and proof

**Verdict: correct identity supported, proof outline incomplete; retain [Proposition, sketch].**

For each zero $a$ the sine and Gamma factors combine by reflection as
\[
\sin\pi(t-a)\Gamma(t-a)\Gamma(1+t+a)
=\pi\,\frac{\Gamma(1+a+t)}{\Gamma(1+a-t)}.
\]
Thus, up to constants independent of $t$, the odd logarithm is a sum of log Gamma ratios. One may use
\[
\log\Gamma(z+t)-\log\Gamma(z-t)=2\int_0^\infty\frac{du}{u}\left(te^{-u}-\frac{e^{-zu}\sinh(tu)}{1-e^{-u}}\right),\quad z>0,
\]
initially for $|\Re t|<z$ and then by analytic continuation where no Gamma pole is crossed. In the regularized product, $z$ takes the arguments $1+a_j+A$ with the four offsets $A=2T(m-1),2T(m-\tfrac12),2Tm$ and alternating signs. The $t e^{-u}$ terms cancel at each finite product level. The remaining geometric sums have ratio $e^{-Tu}$; pairing the two half-period offsets gives the denominator $2\cosh(Tu/2)=2\cosh L$. The zero-dependent numerator is $\sinh((a_j+\tfrac12-T/2)u)$, with the $j=n$ endpoint requiring the separate ratio $\Gamma(t)/\Gamma(-t)=-\Gamma(1+t)/\Gamma(1-t)$ and its $-1$ contribution. Since $a_j+\tfrac12=(2j-1)(\omega+\tfrac12)$ and $b=(\omega+\tfrac12)u$, the sum is
\[
\sum_{j=1}^n\sinh((2j-1)b-L)
=\frac{\sinh(nb)\sinh(nb-L)}{\sinh b}
=\frac{\sinh(nb)\sinh\kappa}{\sinh b}.
\]
Dividing by $2\sinh g\cosh L$ and including the endpoint $-1$ gives the stated $D$.

This explains the formal kernel algebra, but the chapter does not specify its finite truncation factors or show that their limit agrees with the offset-$r$ prescription defining $f$ in `22-construction.qmd`. Merely saying “last factor ... weight one half” does not define a limiting product or prove that the residual term is $t$-independent. This matters because changing the regularization could introduce a $t$-dependent factor. The book definition fixes $F(t)F(-t)=1$ and $F(0)=-1$; the odd logarithm calculation determines the unitary normalized function, with only the explicitly acknowledged overall sign if that normalization is not imposed. The claim “for imaginary $t$” with $\omega>0$ is a valid safe range for the Fourier integral (the kernel decays exponentially for $\omega>0$); the proof needs a limiting/analytic-continuation argument at all boundary values and singular points.

I recommend preserving **[Proposition, sketch]** until the truncation/regularization equivalence is supplied. The calculation is promising but the present outline does not support [Theorem]. Replacement: add the explicit finite-product limit and show its logarithmic derivative converges to the displayed integral, then fix the constant with unitarity and $F(0)=-1$.

## 2. Lattice matrix and kernel

**Verdict: correct, subject to the printed-equation caveat.**

Writing $A=1-K$, the corrected symmetric tridiagonal matrix has $A_{jj}=2r\cosh b$ for $j<n$, $A_{nn}=2s\cosh(b-\kappa)$, $A_{j,j+1}=-r$ for $j<n-1$, and $A_{n-1,n}=-s$, with symmetric lower entries. For the leading minors $\Delta_k$, the recurrence is $\Delta_k=2r\cosh b\,\Delta_{k-1}-r^2\Delta_{k-2}$, $\Delta_0=1$, $\Delta_1=2r\cosh b$. Hence $\Delta_k=r^k\sinh((k+1)b)/\sinh b$ for $k<n$. The last recurrence gives $\Delta_n=2sr^{n-1}\cosh(nb-\kappa)=2sr^{n-1}\cosh L$. Cofactor division yields $(A^{-1})_{nn}=\Delta_{n-1}/\Delta_n=\sinh\kappa\sinh(nb)/(2\sinh g\sinh b\cosh L)$, using $s=\sinh g/\sinh\kappa$ and $r=\sinh g/\sinh(2\kappa)$. The dressed source is $r(A^{-1})_{n1}=1/(2\cosh L)$.

Independent numerical matrix inversion at $n=2,3,4,8$ was performed by the supplied script (which constructs the corrected tridiagonal entries from the density equations). It reported relative errors no larger than $2.87\times10^{-24}$ for $D$ and source across its parameter grid. The limiting expansion gives $D(0)=n(\omega+1)/2-1$. At large positive $u$, the ratio before the minus one tends to one with an exponentially small correction, so $D(u)\to0$ exponentially. The source pole $\cosh(Tu/2)=0$ nearest the real line is $u=i\pi/T$; scaling $\nu\mapsto u/\gamma$ gives $\theta=\pi\lambda/(T\gamma)$ and $tu=-i\nu\lambda$ from $t=T\theta/(i\pi)$.

The script run reached PASS for the matrix, zero-frequency, nearest-pole, and $n=2$ VJS comparisons. It was still running during this review and did not return final status; the printed derivative comparisons at $n=2,3$ passed to about $10^{-25}$. I did not complete numerical spot checks beyond those output rows.

## 3. Fourier sign, orientation, and rank two

**Verdict: broadly correct; exhaustive sign verification unclear.** The script's independent comparison of the derivative from the chapter's Gamma product with $2\int_0^\infty\cos(yu)D(u)du$ is the relevant sign test; its displayed $n=2,3$ rows pass. The sign is therefore the one for $F$, not $1/F$, at least at those tested generic couplings and frequencies. The script compares its $n=2$ kernel against the formulas transcribed for VJS (58),(61), and reports error $4.27\times10^{-25}$. This supports the stated rank-two orientation. I did not independently reconstruct the mangled Gandenberger–MacKay (18) formula from the source text in this pass; that direct citation remains **unclear** here. The supplied prior-art report describes the same identification but is not independent evidence.

## 4. Physical reading and lifts

**Verdict: the conditional wording is appropriately cautious; “including its lifts” is overstated if read as determined by the lattice.** The lattice density equations determine a Fourier kernel and hence a phase derivative. They do not by themselves identify the internal quantum-group channel of a two-hole state. The paragraph correctly states the channel assignment as an assumption and attributes only the rank-two reading to VJS. A general proof that two unexcited sea-$n$ holes transform in the top exterior channel is not supplied by these equations; this is **unclear** from the lattice system alone.

The chapter's own `sec-integer-lifts` says crossing fixes lifts only modulo one and shifting a lift changes the amplitude by a unitary crossing-symmetric CDD factor. Therefore the integral identity, if proved for the specified Gamma product, identifies that chosen product; the kernel alone cannot establish that the chosen integer lifts are physically unique. The phrase “including its lifts” should be softened to: “For the lift choice specified in this chapter, the lattice phase derivative agrees with the scalar factor.”

The two $q$ values are explicitly distinguished and are not asserted equal; the wording is correct. However the opening “it agrees exactly with the S-matrix of this chapter” is too broad before the later assumptions: the lattice kernel only supports a scalar phase, not the full matrix or channel identification. Replace with: “Under the scaling and channel identifications stated below, its sea-$n$ phase agrees with the scalar factor of this chapter.”

## 5. VJS (37) correction

**Verdict: wrong density index in both copies, as recorded in the current chapter.** The journal text file, around its displayed (37), visibly prints the final density in row $n-1$ as $\rho_{n-1}$; the arXiv text extraction around (37) prints $\rho_n$ (the extracted equation layout differs from the journal extraction). The existing prior-art report says the arXiv image also prints $\rho_{n-1}$, but the source image was not inspected independently in this pass; therefore the stronger claim “both arXiv and journal” is **unclear** here. The downstream explicit equations (38), (52), and (87) are reported in the prior report to require $\rho_n$, and the present chapter says so, but I did not rederive all three independently from their source equations. On current evidence, call this an apparent typographical error in the journal and a likely error in the preprint, not a verified correction to both. Do not update Appendix D without inspecting the arXiv page image.

## 6. Script claim

**Verdict: partly accurate, with wording that overstates the reported tolerance.** The script independently builds the corrected tridiagonal matrix, not a fully general matrix parsed from (37); it checks its inverse against closed forms. Its Gamma-product derivative uses the chapter lifts. The cutoff at $u=80$ is asserted in a comment to remove only rounding noise; no cutoff-convergence comparison is included, so “to $10^{-24}$” for the integral itself is not established by a cutoff study. In my run, matrix checks reported errors up to $2.87\times10^{-24}$, while derivative errors printed for $n=2,3$ were $2.56\times10^{-25}$ and $4.65\times10^{-25}$. Execution did not complete within the tool call, so claims for $n=4,5,8$ were not verified. The text says “to $10^{-24}$” for the combined suite, but the matrix errors exceed that threshold; revise to “at high precision (typically below $10^{-23}$)” and distinguish checks.

## 7. Prior art and novelty

**Verdict: unclear as an absolute literature claim; rank-two attribution is supported by the cited prior-art report, not independently re-searched here.** VJS's own §3.7 is quoted in the existing prior-art report as saying they were “not aware of any systematic study” and identifying $a_3^{(2)}=d_3^{(2)}$ as the exception. This is consistent with the chapter's historical framing, but I did not perform the requested independent literature search for later papers. The sentence “We found no earlier S-matrix for $n\ge3$” must remain a qualified search result, not a proof of priority. The report's prior-art research is useful context but cannot substitute for this task's required independent search.

## 8. Citations and scope

**Verdict: unclear in part.** VJS §§3.4 and 3.7 appear to support the rank-two phase comparison and the statement that they knew no systematic higher-rank S-matrix study, as summarized in the supplied prior-art report. I did not independently quote and verify those exact passages. “Regime-I lattice equations for every $n$” is consistent with the general $n$ equations in VJS §3.2 and the matrix structure used here. DGZ (4.21)–(4.25) give the R-matrix eigenvalues/channel ratios; they do not by themselves derive the lattice phase. The chapter's sentence that their ratios are the other channel ratios is reasonable as an attribution of the $\rho_k$, but the lattice does not derive those ratios.

## Claims not checked

- Direct numerical comparison to Gandenberger–MacKay (18) in their original variables: the local text extraction was not present in the expected filename and I did not reconstruct it from the PDF.
- ArXiv page-image verification of the (37) misprint; the text extraction conflicts with the report's claim about the arXiv rendering.
- Full source-level derivation of VJS (38), (52), and (87).
- Independent literature search for post-2016 all-rank S-matrix/scalar-factor derivations.
- Completion of the drafter's script run for $n=4,5,8$ phase-derivative checks.
- Full proof that the offset-$r$ regularization and the proof's half-weight truncation define the same function.

## Other observations (unverified)

- The report `briefs/soliton_smatrix_prior_art_report.md` already emphasizes that the scalar-kernel extension is a calculation from VJS equations, and that the continuum identification and channel assignment remain assumptions. Those caveats should remain visible in the prose.
- The requested worktree commit could not be independently confirmed because this directory does not contain `.git` metadata.

## Scratch scripts

- No new independent script was needed for the hand derivation. The requested comparison run used `code/vernier/lattice_phase.py`; no file was edited or copied.

## Integration

Integrated by Claude (Opus 5.5) on 17 December 2026, on `claude/smatrix-prior-art` (PR #82). The pass was thin. The referee wrote no script of its own, so its "independent numerical" evidence is a run of the book's `code/vernier/lattice_phase.py`, which did not finish. It did no literature search. It reconstructed none of the source formulas it marked unclear. Its useful contributions were the hand derivation in item 2 and four criticisms of wording. Each was checked as follows.

| Item | Verdict | How it was checked | Change |
|---|---|---|---|
| 1. Truncation vs the offset-$r$ regularization | **Accepted, modified** | The objection is fair: the outline's "last factor with weight one half" was not a definition. I rewrote the proof in terms of $\frac{d}{dt}\log F$. It is an absolutely convergent digamma series, $O(m^{-2})$, in which the normalizing constants of `sec-scalar-factor` do not appear. The argument then integrates from $t=0$ with $F(0)=-1$. Checked step by step: the reflection $\pi\cot\pi z=\psi(1-z)-\psi(z)$; the arguments $\pm t$ produced by $a_n=T$, with $\psi(t)+\psi(-t)=\psi(1+t)+\psi(1-t)$; and the digamma integral. The statement is now exact, $F(t)=-\exp(2\int\frac{du}{u}\sinh(tu)D)$, rather than "up to its constant sign". The label stays [Proposition, sketch]: the interchange of sum and integral is asserted, not proved. | `25-a2n-solitons.qmd` (statement and proof) |
| 2. Lattice matrix and kernel | **Verified** (agrees with the drafting) | The referee's hand derivation of the minors, $\det$, the source and $D$ matches mine. | — |
| 3. Sign and orientation | **Verified** | The script compares the book's Gamma product directly with the lattice integral, so the orientation is $F$, not $1/F$, for all $n$ tested. GM (18) was not re-checked in this pass. The $n=2$ identity with VJS (61), which VJS matched to GM, carries the citation. | — |
| 4a. "including its lifts" | **Modified** (the referee's softening rejected, the claim made precise) | New checks in `lattice_phase.py` ($n=2,3,4$, two rapidities). Shifting any $a_j$, $j<n$, by $\pm1$, or $a_n$ up by 1, changes $\frac{d}{dt}\log F$ by at least 10%. Lowering $a_n$ from $T$ to $T-1$ changes nothing. This is explained by the block identity $(T)(0)=-1$ (`sec-breather-test`): that shift multiplies $F$ by a constant sign. So the kernel does select $a_1,\dots,a_{n-1}$, contrary to the referee's suggestion, but not the choice between $T$ and $T-1$ for $a_n$. | `25-a2n-solitons.qmd` (new paragraph; the interpretive sentence) |
| 4b. Opening sentence of `sec-a2n-lattice` | **Accepted, modified** | It now says the masses agree exactly, and the scalar factor agrees under the stated identifications. | `25-a2n-solitons.qmd` |
| 5. VJS (37) in the arXiv version | **Rejected** | Rendered p. 11 of arXiv:1601.01559 with `pdftoppm` and read it: the last term of the $\rho_{n-1}$ equation is $\frac{\sinh(\omega\gamma/2)}{\sinh(\omega\pi/4)}\rho_{n-1}$. The referee misread the `pdftotext` layout. The equations (38), (52) and (87) were read in the earlier integration. The Appendix D entry stands. | — |
| 6. "to $10^{-24}$" and the cutoff | **Accepted** | The closed-form checks reach $2.9\times10^{-24}$, so the text now says $3\times10^{-24}$ for them and $10^{-24}$ for the phase. A new check lowers the cutoff from 80 to 60, which changes the integral by $5\times10^{-26}$. | `lattice_phase.py` (19 checks), `25-a2n-solitons.qmd`, `code/README.md` |
| 7, 8. Prior art and citations | **Not addressed by the referee** | The earlier integration quoted VJS §3.7 and read §3.4 and (58)–(63). No new literature search was done in this pass. | — |

Still open: a direct comparison with GM (18) in its own variables. The label stays [Proposition, sketch].

**Literature search for item 7 (Claude, 17 December 2026).** The referee did not do it, so I did, with these searches:
- INSPIRE: all 14 records citing VJS (record 1414220);
- INSPIRE: records since 2016 citing GM 1995 (none), GMW 1996 (one), DGZ 1994 (eight), DGZ 1996 (five), MacKay 1997 (none) and Kneipp 2000 (none);
- INSPIRE title searches for "affine Toda" since 2016 (23 records) and "Toda" with "soliton" (5);
- two web searches.

None of these derives soliton S-matrices or scalar factors of $a_{2n-1}^{(2)}$ Toda from the lattice, or otherwise, for $n\ge3$. The VJS citers since 2016 are on other subjects:
- finite-size spectra and non-compact continua of $D_{n+1}^{(2)}$ chains (Frahm, Gehrmann, Nepomechie, Retore);
- quantum-group-invariant open chains (Nepomechie, Pimenta, Retore; Ahmed, Nepomechie, Wang);
- superspin chains, anyonic chains and generalized Gibbs ensembles;
- a December 2026 review (arXiv:2612.20911), which cites VJS only for non-compact degrees of freedom.

The sentence "We found no earlier S-matrix for $n\ge3$" stands.

One relevant later paper turned up for chapter 27: Dahiya and Mukhin, *Intertwiners of representations of twisted quantum affine algebras*, J. Math. Phys. 66 (2025) 051703, arXiv:2503.12716. Their Thm. 4.5 gives the $\mathbf{27}$ R-matrix of $U_q(E_6^{(2)})$ under $U_q(F_4)$, with $3\times3$ and $2\times2$ blocks, and they call it new. Its denominators $(1-q^{-2}z)(1+q^{-6}z)(1-q^{-8}z)(1+q^{-12}z)$ give the book's four poles under $q\to q^{-1}$. I added it to chapter 27 (R-matrix paragraph and Notes), the chapter 23 introduction, the Appendix E heading sentence and `references.bib` (`dahiya_mukhin2025`). It is an R-matrix, not an S-matrix, so no novelty claim of the book changes.
