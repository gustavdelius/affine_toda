import Generator
import Mathlib.Analysis.Normed.Operator.Compact.FiniteDimension
open Filter Topology Toda.NN Toda.OS.Gram
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P : ℝ} {R J : Type} [Fintype R] [Fintype J] [Fact (0 < P)]
variable (L : ℝ) (g : GasData J R 0) (X : ℕ → Word P R)

omit [Fintype R] [Fact (0 < P)] in
theorem translate_add (s t : AddCircle P) (x : Word P R) :
    translate s (translate t x) = translate (s+t) x := by
  simp [translate,shift,Function.comp_def,move,add_assoc]

omit [Fintype R] [Fact (0 < P)] in
theorem translate_zero (x : Word P R) : translate 0 x = x := by
  simp [translate,shift,Function.comp_def,move]

/-- A bounded compact shift going around the circle on the whole family
forces a finite-dimensional space, even with indefinite pairings. -/
theorem compact_period (t : AddCircle P) (m : ℕ) (ht : (m+1) • t = 0)
    (f : ℕ → ℕ) (hf : ∀ i, X (f i) = translate t (X i))
    (U : Space →L[ℂ] Space) (hc : IsCompactOperator U)
    (hu : ∀ i, U (vector L g X i) = vector L g X (f i)) :
    FiniteDimensional ℂ (space (K := kernel L g X) (symmetry L g X)) := by
  let h : ∀ i j, kernel L g X i j = kernel L g X j i := symmetry L g X
  have hp (k i : ℕ) : ∃ j, X j = translate (k • t) (X i) ∧
      (U^k) (vector L g X i) = vector L g X j := by
    induction k with
    | zero => exact ⟨i,by rw [zero_smul,translate_zero],by simp⟩
    | succ k ih =>
      obtain ⟨j,hj,hk⟩ := ih
      refine ⟨f j,?_,?_⟩
      · rw [hf,hj,translate_add,succ_nsmul,add_comm]
      · rw [pow_succ',mul_apply_eq_comp,hk,hu]
  let A := U^(m+1)
  have ha : generated h ≤ (A - ContinuousLinearMap.id ℂ Space).ker := by
    apply Submodule.span_le.mpr
    rintro _ ⟨i,rfl⟩
    obtain ⟨j,hj,hk⟩ := hp (m+1) i
    rw [ht,translate_zero] at hj
    change A (vector L g X i) - vector L g X i = 0
    exact sub_eq_zero.mpr (hk.trans (vector_eq L g X hj))
  have hh := (generated h).topologicalClosure_minimal ha
    (A - ContinuousLinearMap.id ℂ Space).isClosed_ker
  have he (x : space h) : A x = x := sub_eq_zero.mp (hh x.2)
  have hk : IsCompactOperator A := by
    unfold A
    rw [pow_succ']
    exact hc.comp_clm (U^m)
  have hi := (hk.comp_clm (space h).subtypeL).codRestrict
    (V := space h) (fun x => show A x ∈ space h by rw [he]; exact x.2)
    (generated h).isClosed_topologicalClosure
  apply isCompactOperator_id_iff_finiteDimensional.mp
  convert hi using 1
  funext x
  exact Subtype.ext (he x).symm

end Toda.OS
