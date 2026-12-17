module

public import TodaResolvent.RieszContour
public import Mathlib.Analysis.Normed.Operator.Banach

/-! Inverse formula and scalar obstruction for a rank-one update on a complex Banach space. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
variable {A : E →L[ℂ] E} (u : E) (l : E →L[ℂ] ℂ)

theorem update_formula (h : IsUnit A) (ne : 1 + l (Ring.inverse A u) ≠ 0) :
    IsUnit (A + l.smulRight u) ∧ Ring.inverse (A + l.smulRight u) =
      (1 - (1 + l (Ring.inverse A u))⁻¹ • (Ring.inverse A * l.smulRight u)) * Ring.inverse A := by
  let P := Ring.inverse A * l.smulRight u
  let c := l (Ring.inverse A u)
  let D := (1 : E →L[ℂ] E) - (1+c)⁻¹ • P
  have q : P * P = c • P := by
    ext x
    change Ring.inverse A (l (Ring.inverse A (l x • u)) • u) =
      l (Ring.inverse A u) • Ring.inverse A (l x • u)
    simp only [map_smul,smul_eq_mul,smul_smul]
    rw [mul_comm]
  have e : P + P * P = (1+c) • P := by rw [q,add_smul,one_smul]
  have r : (1+P) * D = 1 := by
    unfold D
    rw [mul_sub,mul_one,mul_smul_comm,add_mul,one_mul,e,inv_smul_smul₀ ne,add_sub_cancel_right]
  have s : D * (1+P) = 1 := by
    unfold D
    rw [sub_mul,one_mul,smul_mul_assoc,mul_add,mul_one,e,inv_smul_smul₀ ne,add_sub_cancel_right]
  have t : IsUnit (1+P) := ⟨⟨_,D,r,s⟩,rfl⟩
  have d : Ring.inverse (1+P) = D := by
    calc
      _ = Ring.inverse (1+P) * ((1+P)*D) := by rw [r,mul_one]
      _ = D := Ring.inverse_mul_cancel_left _ _ t
  have a : A + l.smulRight u = A * (1 + P) := by
    rw [mul_add,mul_one]
    exact congrArg (A + ·) (Ring.mul_inverse_cancel_left A _ h).symm
  rw [a,Ring.inverse_mul (Or.inl h),d]
  exact ⟨h.mul t,rfl⟩

theorem update_ne [CompleteSpace E] (h : IsUnit A) (g : IsUnit (A + l.smulRight u)) :
    1 + l (Ring.inverse A u) ≠ 0 := by
  intro zero
  have e : (A + l.smulRight u) (Ring.inverse A u) = 0 := by
    change (A * Ring.inverse A) u + l (Ring.inverse A u) • u = 0
    rw [Ring.mul_inverse_cancel _ h]
    change u + l (Ring.inverse A u) • u = 0
    simpa only [add_smul,one_smul] using (show (1 + l (Ring.inverse A u)) • u = 0 by rw [zero,zero_smul])
  have a := (ContinuousLinearMap.isUnit_iff_bijective.mp g).1 (e.trans (map_zero _).symm)
  rw [a,map_zero,add_zero] at zero
  exact one_ne_zero zero

theorem distinct_updates (h : IsUnit A) {s t : ℂ} (ne : s ≠ t) :
    IsUnit (A + l.smulRight (s • u)) ∨ IsUnit (A + l.smulRight (t • u)) := by
  by_cases hs : 1 + l (Ring.inverse A (s • u)) ≠ 0
  · exact Or.inl (update_formula _ _ h hs).1
  right
  apply (update_formula _ _ h ?_).1
  push Not at hs
  intro ht
  rw [map_smul,map_smul,smul_eq_mul] at hs ht
  have k : l (Ring.inverse A u) ≠ 0 := by
    intro a
    rw [a,mul_zero,add_zero] at hs
    exact one_ne_zero hs
  exact ne (mul_right_cancel₀ k (add_left_cancel (hs.trans ht.symm)))

end Toda.Riesz
