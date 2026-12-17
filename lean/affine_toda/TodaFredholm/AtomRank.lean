module

public import TodaDet.Intrinsic
public import TodaSchatten.Trace
public import Mathlib.Analysis.Normed.Operator.Compact.FredholmAlternative

/-! A one-dimensional test for zeros of the determinant. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology InnerProductSpace
open scoped _root_.Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E] {A : E →L[ℂ] E}

theorem det_rankOne (x y : E) :
    Det.detOneAdd (rankOne ℂ x y) = 1 + inner ℂ y x := by
  refine Det.NuclearLimit.det ⟨Unit,fun _ => x,fun _ => y,inferInstance,
    (hasSum_fintype _).summable,?_,?_⟩
  · simp
  apply tendsto_const_nhds.congr'
  filter_upwards [eventually_ge_atTop ({()} : Finset Unit)] with s hs
  have : Unique s := ⟨⟨⟨(),hs (by simp)⟩⟩,fun _ => Subtype.ext (Subsingleton.elim _ _)⟩
  let _ : DecidableEq Unit := fun a b => Classical.propDecidable (a = b)
  rw [Matrix.det_unique,Matrix.add_apply,Matrix.one_apply_eq,Matrix.of_apply]

theorem det_zero : Det.detOneAdd (0 : E →L[ℂ] E) = 1 := by
  simpa using det_rankOne (0 : E) 0

omit [SecondCountableTopology E] [CompleteSpace E] in
theorem rankOne_class (x y : E) : Summable (rankOne ℂ x y).singularValue := by
  apply (rankOne ℂ x y).nuclearENorm_ne_top_iff_summable.mp
  rw [rankOne_def,ContinuousLinearMap.nuclearENorm_smulRight]
  exact ENNReal.mul_ne_top eNorm_ne_top eNorm_ne_top

omit [SecondCountableTopology E] [CompleteSpace E] in
theorem neg_comp_class (h : Summable A.singularValue) (T : E →L[ℂ] E) :
    Summable (-(T.comp A)).singularValue := by
  apply (-(T.comp A)).nuclearENorm_ne_top_iff_summable.mp
  rw [ContinuousLinearMap.nuclearENorm_neg]
  have q := T.nuclearENorm_comp_comp_le A (ContinuousLinearMap.id ℂ E)
  have r : ‖T‖ₑ * A.nuclearENorm * ‖ContinuousLinearMap.id ℂ E‖ₑ ≠ ⊤ :=
    ENNReal.mul_ne_top (ENNReal.mul_ne_top eNorm_ne_top
      (A.nuclearENorm_ne_top_iff_summable.mpr h)) eNorm_ne_top
  exact (q.trans_lt r.lt_top).ne

theorem det_unit_of_mul (h : Summable A.singularValue)
    (m : ∀ B : E →L[ℂ] E, Summable B.singularValue →
      Det.detOneAdd (A + (1 + A).comp B) = Det.detOneAdd A * Det.detOneAdd B) :
    Det.detOneAdd A ≠ 0 ↔ IsUnit (1 + A) := by
  constructor
  · intro n
    have k := ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top
      (A.nuclearENorm_ne_top_iff_summable.mpr h)
    rcases k.hasEigenvalue_or_mem_resolventSet (show (-1 : ℂ) ≠ 0 by simp) with e|e
    · obtain ⟨x,hx⟩ := e.exists_hasEigenvector
      have ax : A x = (-1 : ℂ) • x := hx.apply_eq_smul
      have nz : inner ℂ x x ≠ 0 := inner_self_ne_zero.mpr hx.2
      let y := -(inner ℂ x x)⁻¹ • x
      have xy : inner ℂ x y = -1 := by
        unfold y
        rw [inner_smul_right,neg_mul,inv_mul_cancel₀ nz]
      have z : (1 + A).comp (rankOne ℂ y x) = 0 := by
        ext1 v
        simp [rankOne_apply,y,ax]
      have g := m _ (rankOne_class y x)
      rw [z,add_zero,det_rankOne,xy,add_neg_cancel,mul_zero] at g
      exact (n g).elim
    · rw [spectrum.mem_resolventSet_iff, ← IsUnit.neg_iff] at e
      simpa only [map_neg,map_one,neg_sub,sub_neg_eq_add,add_comm] using e
  · rintro ⟨u,hu⟩ n
    let T : E →L[ℂ] E := ↑u⁻¹
    have a : (1 + A) * T = 1 := by rw [← hu]; exact u.mul_inv
    have p : A + (1 + A).comp (-(T.comp A)) = 0 := by
      change A + (1 + A) * (-(T * A)) = 0
      rw [mul_neg,← mul_assoc,a,one_mul,add_neg_cancel]
    have g := m _ (neg_comp_class h T)
    rw [p,det_zero,n,zero_mul] at g
    exact one_ne_zero g

end Toda.Fred
