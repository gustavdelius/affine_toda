module

public import TodaGeneration.Base

/-! Laplace integrals of individual orbits. No measurability of the
semigroup in the operator norm is assumed. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

variable {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω : ℝ} {z : ℂ}
variable (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hz : ω < z.re)
include u g hz

omit u hz [CompleteSpace E] [SMulCommClass ℂ ℝ E] [IsScalarTower ℝ ℂ E] [NormedSpace ℝ E] in
theorem lap_bound (z : ℂ) (f : E) {t : ℝ} (ht : 0 < t) :
    ‖exp (-z*t) • U t f‖ ≤ (C * Real.exp ((ω-z.re)*t)) * ‖f‖ := by
  rw [norm_smul,norm_exp,mul_re,ofReal_re,ofReal_im,mul_zero,sub_zero,neg_re]
  refine (mul_le_mul_of_nonneg_left ((U t).le_opNorm f) (Real.exp_pos _).le).trans ?_
  rw [← mul_assoc]
  refine mul_le_mul_of_nonneg_right ((mul_le_mul_of_nonneg_left (g t ht)
    (Real.exp_pos _).le).trans (le_of_eq ?_)) (norm_nonneg _)
  rw [mul_left_comm,← Real.exp_add]
  congr 2
  ring

omit [CompleteSpace E] [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] in
theorem lap_int (f : E) :
    IntegrableOn (fun t : ℝ => exp (-z*t) • U t f) (Ioi 0) := by
  have a : Continuous (fun t : ℝ => exp (-z*t)) := by fun_prop
  refine (((integrableOn_exp_mul_Ioi (sub_neg.mpr hz) 0).const_mul C).mul_const ‖f‖).mono'
    ((a.continuousOn.smul ((u.strong f).mono Ioi_subset_Ici_self)).aestronglyMeasurable
      measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  exact lap_bound g z f ht

end Toda.Generation
