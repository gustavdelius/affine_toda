module

public import TodaMatrices.DefectDelay
public import Mathlib.Tactic.Linarith

/-! Delay on the real axis away from poles, and its asymptotic action. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Complex Toda.Classical Filter Topology ZMod AddChar
open scoped Real

theorem delay_norm (γ u : ℝ) :
    ‖delay γ u‖^2 =
      ((Real.exp (-u) + Real.sin γ)^2 + Real.cos γ ^ 2) /
      ((Real.exp (-u) - Real.sin γ)^2 + Real.cos γ ^ 2) := by
  rw [delay, norm_div, div_pow, ← normSq_eq_norm_sq, ← normSq_eq_norm_sq,
    ← ofReal_neg u, ← ofReal_exp, ← neg_mul, exp_mul_I, exp_mul_I, cos_neg, sin_neg]
  simp [normSq_apply, ← ofReal_sin, ← ofReal_cos, -ofReal_exp, -ofReal_neg]
  ring

theorem delay_gt_one {γ u : ℝ} (hs : 0 < Real.sin γ)
    (hd : 0 < (Real.exp (-u) - Real.sin γ)^2 + Real.cos γ ^ 2) :
    1 < ‖delay γ u‖ := by
  have e : 1 < ‖delay γ u‖^2 := by
    rw [delay_norm, one_lt_div hd]
    nlinarith [mul_pos (Real.exp_pos (-u)) hs]
  nlinarith [norm_nonneg (delay γ u)]

private theorem small_exp :
    Tendsto (fun u : ℝ => exp (u:ℂ)) atBot (𝓝 0) := by
  simpa only [ofReal_exp, ofReal_zero] using (tendsto_ofReal_iff.mpr Real.tendsto_exp_atBot)

theorem slow (γ : ℂ) : Tendsto (fun u : ℝ => delay γ u) atBot (𝓝 1) := by
  have h (a : ℂ) : Tendsto (fun u : ℝ => 1 - a*exp (u:ℂ)) atBot (𝓝 1) := by
    simpa only [mul_zero, sub_zero] using (tendsto_const_nhds (x := (1:ℂ))).sub
      (small_exp.const_mul a)
  have e := (h (I*exp (γ*I))).div (h (I*exp (-(γ*I)))) one_ne_zero
  rw [div_one] at e
  refine e.congr' (Eventually.of_forall fun u => ?_)
  dsimp only [delay, Pi.div_apply]
  conv_rhs => rw [← mul_div_mul_right _ _ (exp_ne_zero (u:ℂ))]
  rw [sub_mul, sub_mul, ← exp_add,
    neg_add_cancel, exp_zero]

theorem fast (γ : ℂ) : Tendsto (fun u : ℝ => delay γ u) atTop (𝓝 (exp (2*γ*I))) := by
  have h : Tendsto (fun u : ℝ => exp (-(u:ℂ))) atTop (𝓝 0) := by
    simp only [← ofReal_neg]
    exact small_exp.comp (show Tendsto (fun t : ℝ => -t) atTop atBot from tendsto_neg_atTop_atBot)
  have e := (h.sub_const (I*exp (γ*I))).div (h.sub_const (I*exp (-(γ*I))))
    (by simp [I_ne_zero, exp_ne_zero])
  rw [zero_sub, zero_sub, neg_div_neg_eq, mul_div_mul_left _ _ I_ne_zero,
    ← exp_sub, show γ*I - -(γ*I) = 2*γ*I by ring] at e
  exact e

theorem self_delay (u : ℂ) :
    delay (π/2) u = (exp (-u) + 1)/(exp (-u) - 1) := by
  rw [delay, ← neg_mul, exp_mul_I, exp_mul_I, cos_neg, sin_neg]
  simp [cos_pi_div_two, sin_pi_div_two, I_mul_I]

variable {h : ℕ} [NeZero h]

theorem fast_rotation (a j : ZMod h) (E : ℂ) :
    1 + wave a j * (exp (2*(angle a : ℂ)*I)*E) = 1 + wave a (j+1)*E := by
  rw [← phase_exp, wave, wave, mul_add, mul_one, map_add_eq_mul, mul_assoc]

theorem delayed_species {a : ZMod h} (ha : a ≠ 0) (u : ℝ)
    (hd : 0 < (Real.exp (-u) - Real.sin (angle a))^2 + Real.cos (angle a) ^ 2) :
    1 < ‖delay (angle a) u‖ := by
  apply delay_gt_one _ hd
  have e := particle_positive ha (show (0:ℝ)<1 by norm_num)
  unfold particleMass at e
  linarith

end Toda.Defect
