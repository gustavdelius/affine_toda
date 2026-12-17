module

public import TodaSector.Base
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

/-! An integrable exponential bound in the real coordinate and inverse
square decay in the imaginary coordinate make both distant rays vanish. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Complex Filter Set MeasureTheory
open scoped Topology Interval
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {F : ℂ → E} {a b c y : ℝ}

theorem ray_limit {t v M : ℝ} (ht : 0 < t) (_hc : v < c)
    (d : ∀ z : ℂ, c ≤ |z.im| →
      ‖F z‖ ≤ Real.exp (-t*z.re) * (M * ((|z.im|-v)⁻¹)^2)) :
    Tendsto (fun y : ℝ => ray F b y) atTop (𝓝 0) ∧
      Tendsto (fun y : ℝ => ray F b (-y)) atTop (𝓝 0) := by
  let C := ∫ x : ℝ in Ioi b, Real.exp (-t*x)
  have i := integrableOn_exp_mul_Ioi (neg_neg_of_pos ht) b
  have q (u : ℝ) (h : c ≤ |u|) : ‖ray F b u‖ ≤ C * (M * ((|u|-v)⁻¹)^2) := by
    unfold C ray
    rw [← integral_mul_const]
    refine norm_integral_le_of_norm_le (i.integrable.mul_const _) (Eventually.of_forall fun x => ?_)
    simpa using d (x + u * I) (by simpa using h)
  have p : Tendsto (fun y : ℝ => y - v) atTop atTop := by
    simp_rw [sub_eq_add_neg]
    exact tendsto_atTop_add_const_right _ _ tendsto_id
  have g : Tendsto (fun y : ℝ => C * (M * ((y-v)⁻¹)^2)) atTop (𝓝 0) := by
    simpa only [Function.comp_def,zero_pow (by decide : 2 ≠ 0),mul_zero] using
      (((tendsto_inv_atTop_zero.comp p).pow 2).const_mul M).const_mul C
  constructor
  · refine squeeze_zero_norm' ?_ g
    filter_upwards [eventually_ge_atTop c,eventually_ge_atTop (0:ℝ)] with y hy hy0
    simpa only [abs_of_nonneg hy0] using q y (hy.trans (le_abs_self _))
  · refine squeeze_zero_norm' ?_ g
    filter_upwards [eventually_ge_atTop c,eventually_ge_atTop (0:ℝ)] with y hy hy0
    simpa only [abs_neg,abs_of_nonneg hy0] using q (-y) (by rwa [abs_neg,abs_of_nonneg hy0])

end Toda.Sector
