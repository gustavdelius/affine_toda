module

public import TodaHeat.PhaseLog
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! The Darboux profile for the one-bound-state Pöschl–Teller well. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Real Filter Topology

def potential (a x : ℝ) : ℝ := -2*a^2/(cosh (a*x))^2
def slope (a x : ℝ) := a*tanh (a*x)
def bump (a x : ℝ) := a^2 - slope a x ^ 2

theorem bump_eq (a x : ℝ) : bump a x = a^2/(cosh (a*x))^2 := by
  rw [bump,slope,tanh_eq_sinh_div_cosh]
  field_simp [(cosh_pos (a*x)).ne']
  linear_combination a^2 * cosh_sq_sub_sinh_sq (a*x)

theorem potential_bump (a x : ℝ) : potential a x = -2*bump a x := by
  rw [potential,bump_eq,mul_div_assoc]

theorem slope_deriv (a x : ℝ) : HasDerivAt (slope a) (bump a x) x := by
  have p := (hasDerivAt_id' x).const_mul a
  have h := (hasDerivAt_sinh (a*x)).comp x p
  have g := (hasDerivAt_cosh (a*x)).comp x p
  rw [show slope a = fun y => a*(sinh (a*y)/cosh (a*y)) by funext y; rw [slope,tanh_eq_sinh_div_cosh]]
  refine ((h.div g (cosh_pos (a*x)).ne').const_mul a).congr_deriv ?_
  rw [bump_eq]
  dsimp only [Function.comp_def]
  rw [← mul_div_assoc]
  congr 1
  linear_combination a^2 * cosh_sq_sub_sinh_sq (a*x)

theorem bump_deriv (a x : ℝ) : HasDerivAt (bump a) (-2*slope a x*bump a x) x := by
  refine (((slope_deriv a x).pow 2).const_sub (a^2)).congr_deriv ?_
  norm_num

theorem slope_left {a : ℝ} (ha : 0 < a) : Tendsto (slope a) atBot (𝓝 (-a)) := by
  have e (x : ℝ) : slope a x = a*((exp (a*x)^2-1)/(exp (a*x)^2+1)) := by
    rw [slope,tanh_eq,exp_neg]
    have h := (exp_pos (a*x)).ne'
    congr 1
    field_simp
  have p : Tendsto (fun x : ℝ => exp (a*x)^2) atBot (𝓝 (0:ℝ)) := by
    simpa using (tendsto_exp_atBot.comp ((tendsto_const_mul_atBot_of_pos ha).mpr tendsto_id)).pow 2
  rw [funext e]
  simpa using ((p.sub_const 1).div (p.add_const 1) (by norm_num)).const_mul a

theorem slope_right {a : ℝ} (ha : 0 < a) : Tendsto (slope a) atTop (𝓝 a) := by
  simpa only [Function.comp_def,slope,mul_neg,tanh_neg,neg_neg] using!
    ((slope_left ha).comp tendsto_neg_atTop_atBot).neg

end Toda.Well
