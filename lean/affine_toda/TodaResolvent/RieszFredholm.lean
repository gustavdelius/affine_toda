module

public import TodaResolvent.RieszBirman
public import Mathlib.Analysis.Normed.Operator.Compact.FredholmAlternative

/-! Failure of invertibility is exactly an eigenvalue under the compact Birman–Schwinger hypothesis. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℂ F] [CompleteSpace F]
variable (G : E → E → Prop) (L : E →L[ℂ] F) (B : F →L[ℂ] E) (S : E →L[ℂ] E)

theorem fredholm (h : ∀ x y, G x y ↔ S y = x)
    (c : IsCompactOperator (L.comp (S.comp B))) :
    (∃ x, x ≠ 0 ∧ shifted G L B x 0) ↔ ¬ IsUnit (birman L B S) := by
  rw [eigen G L B S h]
  constructor
  · rintro ⟨t,ne,e⟩ u
    exact ne ((ContinuousLinearMap.isUnit_iff_bijective.mp u).1 (e.trans (map_zero _).symm))
  · intro u
    rcases c.hasEigenvalue_or_mem_resolventSet (show (-1 : ℂ) ≠ 0 by simp) with p|p
    · obtain ⟨t,ht⟩ := p.exists_hasEigenvector
      have a : L (S (B t)) = (-1 : ℂ) • t := ht.apply_eq_smul
      exact ⟨t,ht.2,show t + L (S (B t)) = 0 by rw [a,neg_one_smul,add_neg_cancel]⟩
    · exfalso
      apply u
      rw [spectrum.mem_resolventSet_iff, ← IsUnit.neg_iff] at p
      change IsUnit (1 + L.comp (S.comp B))
      simpa only [map_neg,map_one,neg_sub,sub_neg_eq_add,add_comm] using p

theorem isolated {R : ℂ → E →L[ℂ] E} {z : ℂ} (h : Resolves G R z)
    (c : ∀ᶠ w in 𝓝[≠] z, IsCompactOperator (L.comp ((R w).comp B)))
    (no : ∀ᶠ w in 𝓝[≠] z, ¬ ∃ x, x ≠ 0 ∧ shifted G L B x ((w-z) • x)) :
    Resolves (shifted G L B) (fun w => konno L B (R w) (Ring.inverse (birman L B (R w)))) z := by
  apply perturbed L B _ h
  filter_upwards [h,c,no] with w hw cw nw
  let G' := fun x y => G x (y + (w-z) • x)
  have e : ∀ x y, G' x y ↔ R w y = x := by
    intro x y
    unfold G'
    rw [hw,add_sub_cancel_right]
  have u : IsUnit (birman L B (R w)) := by
    by_contra n
    obtain ⟨x,nx,hx⟩ := (fredholm G' L B (R w) e cw).mpr n
    apply nw
    exact ⟨x,nx,by simpa only [shifted,G',zero_sub,neg_add_eq_sub] using hx⟩
  constructor
  · exact fun x => congrArg (fun P : F →L[ℂ] F => P x) (Ring.inverse_mul_cancel _ u)
  · exact fun x => congrArg (fun P : F →L[ℂ] F => P x) (Ring.mul_inverse_cancel _ u)

end Toda.Riesz
