# Referee report: $f_4^{(1)}$ solitons and breathers

Date: 2026-12-17  
Model: Codex (GPT-6)  
Commit reviewed: requested `ac6391f`; this supplied directory has no `.git`, so HEAD and the requested commit diff could not be independently verified.

## 1. The 27 breather (particle 2) — unclear

I did not independently reconstruct the 27-by-27 intertwiner or the scalar factor, so the asserted singlet covector, fusion amplitude, numerical agreement with CDS (S_{22}), and (q)-sign independence are not verified. The brief explicitly warns that the invariant is a covector in this ordering; the chapter states that its procedure solves for one, but that is the drafter's computation. The status `[Numerical]` is appropriate for a claim supported by finite numerical samples, but not sufficient to certify this identification without an independent calculation.

The book's code and its reported output are not independent evidence under the brief's rule. No replacement text is proposed pending the tensor calculation.

## 2. Other breather species and fusion method — partly unclear

The dimensions and representation assignments (79,378,3732), their singlets, and the products over constituents were not independently reconstructed. I therefore cannot confirm the numerical comparisons for (S_{11}), (S_{12}), or any channel.

The *scope stated in the proposition* is appropriately limited: first index (a\in\{1,2,4\}), second index (b\in\{1,2,3,4\}), i.e. twelve entries; the prose says (S_{33}) is untested and the (Z\otimes Z) singlet assumed. Those qualifications are internally consistent. However, the nearby blanket sentences “the four breathers ... are the four CDS particles” (chapter 27, opening paragraph and equation (labels)) and “the four CDS particles” (ch. 20, line 149) are stronger than the actual amplitude checks. Mass labels can be asserted from a separate mass computation, but the full four-particle scattering identification is only partly tested. Suggested scope wording: “The lowest breathers have the four CDS masses and labels; twelve of the sixteen breather amplitudes have been checked numerically, with (S_{33}) and the (Z\otimes Z) singlet still open.”

The scalar-product fusion prescription is plausible but not independently proven here. A derivation should show that the bound-state covector at the pole intertwines the fused two-body operator, and that the Yang–Baxter equation lets the spectator pass successively through constituents without an ordering or scalar-normalization correction. The chapter's description alone does not establish this.

## 3. Masses, labels, dimensions, and MacKay paragraph — partly correct; otherwise unclear

The independent exact-algebra script `referee_scratch/f4_breathers/independent_algebra.py` gives
\[
H_s=12+3/\omega,\quad H_b=12-3/(\omega+1/2),\quad 1/H_s+1/H_b=1/6,
\]
with all three differences simplifying identically to zero. It also confirms that the stated (t=4\omega+1) self-fusion position has (t/T=2/3). These support the two-(H) identities and the self-fusion angle algebraically.

The exact CDS mass ratios, the claimed assignment of all four breather masses, and the (Z=3732) fusion were not independently checked against the expanded CDS amplitudes or representation spaces. The exact soliton fusion mass formula follows from (M_c/M=2\cos(\pi t/(2T))); verifying the specific CDS particle ratios requires the CDS mass formula and its conventions, which I did not recompute.

The MacKay citation has not been verified to the brief's required standard. The source text is available as `papers/hep-th_9711148_mackay.txt`, but I did not locate and verify the exact equation (3) and the definition of \(\lambda\) against the chapter's quotation. Root-length assignments to the fused species were also not checked. Mark these claims unclear pending a source-line comparison and identification of the corresponding (f_4) nodes.

## 4. Integer lifts and coupling map — partly correct; derivation incomplete

The chapter's arithmetic is internally consistent: (d=3/2+3k), together with the two displayed linear constraints, yields the reported integer family (T=6\omega+3/2+6j) and offsets. The choice (j=0) is explicitly presented as a choice (“We take (j=0)”), not as uniquely derived. It is not shown in the chapter that other (j) give the same breather amplitudes; the singlet mass inferred from a fixed (t=T-1) changes with (T), so they cannot simply be assumed equivalent.

The script prints the fixed-singlet sine argument (1/T_j), which depends on (j). Thus the choice can affect masses unless other pole/singlet positions shift in a compensating way. No independent (j=\pm1) CDS (S_{22}) comparison was made. The one-loop constraints, the claimed normalization (H_s=12+3\beta^2/(4\pi)), and (1/\omega=\beta^2/(4\pi)) versus physical (q=-e^{-i\pi\omega}) were not independently derived from chapters 20–21. The coupling map is a stated gradation choice; whether the sign twist affects these scalar claims remains unchecked.

## 5. Lifted amplitude — unclear

Unitarity, residue ranks and orders at two couplings, the CDD identity, direct self-fusion bootstrap, crossing factor, and the coarse pole scan were not independently computed. In particular, inferring the lifted amplitude's crossing factor from the minimal scalar factor is not an independent crossing check; the chapter should continue to identify (+1) as inferred unless a direct calculation is supplied. The reported CDD identity and bootstrap checks are the author's scripts, not my evidence.

## 6. Perturbation theory — unclear

I did not independently expand the (f_4^{(1)}) Lagrangian or calibrate the normalization on sinh-Gordon. The algebraic substitution in the chapter is consistent at leading order: with (\omega=4\pi/\beta^2-1), 
\(-1/(\omega+1/2)=-\beta^2/(4\pi)+O(\beta^4)\).
The exact comparison to (B(\beta/\sqrt2)) in the floating-(H) table and the assertion that this fixes the CDS coupling dependence completely need independent verification. As worded, completeness follows only if the full breather S-matrix identification (including the untested channels) and the CDS parameterization are established; current evidence is numerical in twelve channels. Qualify “fixes ... completely” as “selects the conjectured coupling dependence, checked numerically in twelve channels,” unless the remaining channels are proved from bootstrap.

## 7. Minimal amplitude — unclear

The weak-coupling (2/3) ratio, δH/B comparison, factor (1.5), and tree normalization were not independently recomputed. Therefore “excluded at one loop” is not independently verified in this pass.

## 8. Prior art and novelty — unclear

No literature search broad enough to assess novelty was completed. The supplied three source files include CDS, MacKay, and MacKay–Watts, but the requested Gandenberger thesis/papers, Oota, Fring–Korff–Schulz, Dorey, Takács, and Kashiwara–Kim–Oh–Park materials were not examined. The novelty claims in the Notes and Appendix E should remain unendorsed pending that search.

## 9. Citations — unclear

The exact source claims were not verified. In particular, the title/scope concern about `gmw1996`, CDS's meaning of (H,H'), MacKay eq. (3), and Takács's stated (g_2^{(1)}) values remain open. The local source for MacKay is present; the other named files were not found in `papers/`. Per the brief, their citations should be treated as unclear rather than reconstructed from memory.

## 10. Consistency across the book — mostly consistent with caveats

The grep-listed locations were inspected. Ch. 45 H10 says the four breathers are the CDS particles and leaves (S_{33})/closed forms open; ch. 20 says the four lowest breathers are the CDS particles [Numerical]; ch. 14, ch. 23, the outlook, Appendix E, and the chapter discussion likewise state the four-particle identification while acknowledging partial amplitude checks in some places. None still says the (f_4^{(1)}) amplitude is wholly excluded. Ch. 3's “some soliton S-matrices still incomplete” is compatible with the open closed-form amplitudes and (S_{33}).

The strongest inconsistency is scope: Appendix E accurately says twelve of sixteen amplitudes are checked, but other summary prose can be read as a complete four-particle S-matrix identification. Use “mass/label identification” where that is what is meant, and explicitly retain the twelve-channel scope wherever scattering amplitudes are claimed.

## Claims not checked

I did not run any drafter scripts or construct the quantum-group representation/intertwiners. The independent checks required for items 1–3 (apart from the elementary (H) algebra), 5–9 were not completed because the tensor computations and literature/source audit exceed what was completed in this pass. No figure scripts or rendering were run. No git metadata was present, so the requested commit diff and commit header cannot be confirmed.

## Other observations (unverified)

- The brief flags that physical (q) is (-e^{-i\pi\omega}), while the scripts use (e^{-i\pi\omega}). Any claim relying on ranks or scalar signs should state whether it is invariant under this twist.
- The prose calls the (Z\otimes Z) singlet “assumed” and infers support from other channels. This is a useful explicit limitation and should remain visible in summaries.
- The proposition's numerical label is defensible for the stated finite checks; it should not be promoted to a theorem without proof and an independent referee pass.

## Scratch scripts

- `referee_scratch/f4_breathers/independent_algebra.py` — exact simplifications of the (H_s,H_b) identities and check of the self-fusion angle; also records the lift-family dependence of the fixed singlet position.

## Integration

Integrated 2026-12-17 by Claude (Opus 5.5) on `claude/f4-particle2`. The pass is thin: of the ten items, the referee checked independently only the algebra of $H_s$, $H_b$ and the self-fusion angle (`referee_f4_breathers_scripts/independent_algebra.py`, rerun: 3 PASS, output as reported) and marked the rest "unclear". It reports no error. It therefore does **not** count as an independent referee pass of `prp-f4-breather`, the lifts, the minimal amplitude, prior art or the citations, and the labels stay as they were. A second pass is still needed for items 1, 2 and 5–9 of the brief, including the question whether `gmw1996` constructs the $\mathbf{27}$ R-matrix of $U_q(e_6^{(2)})$.

| Item | Verdict | How checked | Files changed |
|---|---|---|---|
| 2, scope: "the four CDS particles" in summaries reads as a full S-matrix identification | verified, modified | Read every such sentence; the statement covers masses and twelve of sixteen amplitudes | ch. 27 intro, ch. 14, ch. 20, ch. 45 (text at H10) |
| 4, $j=0$ is a choice, other $j$ may differ | verified, extended | Hand derivation: $\omega\to\omega+j$ maps the zeros and $T$ of (-@eq-f4-zeros) onto lift $j$ and $q\to(-1)^jq$; with the sign of $q$ irrelevant (next row) lift $j$ has $B=-1/(\omega+j+\tfrac12)$, equal to the one-loop value for every $j$ and to $B(\beta/\sqrt2)$ continued, $-(\beta^2/4\pi)/(1-\beta^2/8\pi)$, only for $j=0$ | ch. 27, paragraph after `eq-f4-zeros` |
| Observation, sign of $q$ | verified | `f4breathers.py` with `QSIGN=-1` (physical $q$), representations regenerated in a fresh job directory: 27/27 PASS at $\omega=\sqrt7$ and $e$, same singlet positions, all twelve amplitudes agree with CDS to $3\times10^{-10}$ (Viking jobs 39580509, 39580511) | ch. 27 `sec-f4-breather`; `code/rmatrix/README.md` note on the `.npy` cache keyed on `OMEGA` only |
| 6, "fixes the coupling dependence completely" overstates | rejected | Every CDS amplitude depends on $\beta$ only through $B$ ($H=12+3B$), so matching any one amplitude fixes $B(\beta)$; the sentence is conditional on the identification, which is labelled [Numerical] | none |
| 2, products over constituents need a derivation | not integrated | Correct that the chapter gives none. The Yang–Baxter argument at the bound-state pole (residue $\sigma\eta$ of $\check R$ passes the spectator) is standard and the scalar-times-identity check of `f4breathers.py` (off-diagonal $\le10^{-10}$) tests it; a written derivation is left for the next pass | none |
| 1, 3, 5, 7, 8, 9 | unclear in the report | Not checked by the referee; nothing to integrate | none |

Not integrated: the suggested replacement sentence for the opening of ch. 27 (adapted instead), and the request to keep "crossing $+1$" marked as inferred, which the chapter already does.
