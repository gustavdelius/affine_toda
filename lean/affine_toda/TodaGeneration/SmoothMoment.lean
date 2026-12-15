module

public import TodaGeneration.SmoothTail
public import TodaGeneration.Laplace

/-! The first moment of a damped orbit is the square of the Laplace
resolvent. No operator-valued measurability assumption is used. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Laplace (ν)
open scoped FourierTransform RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]
  {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω c M : ℝ}

variable (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t))
  {z : ℂ} (hz : ω < z.re)
include u g hz

omit [CompleteSpace E] [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] in
theorem moment_int (f : E) :
    Integrable (fun t : ℝ => t • (exp (-z*t) • U t f)) ν := by
  have i : IntegrableOn (fun t : ℝ => t * Real.exp (-(z.re-ω)*t)) (Ioi 0) := by
    simpa only [Real.rpow_one] using
      integrableOn_rpow_mul_exp_neg_mul_rpow (by norm_num : (-1:ℝ) < 1) zero_lt_one (sub_pos.mpr hz)
  have b : Continuous (fun t : ℝ => exp (-z*t)) := by fun_prop
  have d : ContinuousOn (fun t : ℝ => t • (exp (-z*t) • U t f)) (Ioi 0) :=
    continuous_id.continuousOn.smul (b.continuousOn.smul ((u.strong f).mono Ioi_subset_Ici_self))
  refine (i.mul_const (C*‖f‖)).mono' (d.aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  rw [norm_smul,norm_smul,norm_exp,mul_re,ofReal_re,ofReal_im,mul_zero,sub_zero,neg_re,
    Real.norm_eq_abs,abs_of_pos (show 0 < t from ht)]
  have q := ((U t).le_opNorm f).trans (mul_le_mul_of_nonneg_right (g t ht) (norm_nonneg _))
  refine (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left q (Real.exp_pos _).le)
    (show 0 < t from ht).le).trans (le_of_eq ?_)
  rw [show -(z.re-ω)*t = -z.re*t + ω*t by ring,Real.exp_add]
  ring

omit [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] in
theorem lap_squared (f : E) :
    (∫ t : ℝ, t • (exp (-z*t) • U t f) ∂ν) = lap U z (lap U z f) := by
  have i := lap_int u g hz f
  rw [time_triangle i (moment_int u g hz f)]
  unfold lap
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  rw [← (U t).integral_comp_comm i,← integral_smul]
  refine setIntegral_congr_fun measurableSet_Ioi fun v hv => ?_
  rw [u.law t v ht hv,ofReal_add,mul_add,exp_add,map_smul,mul_apply_eq_comp,smul_smul]

end Toda.Generation
