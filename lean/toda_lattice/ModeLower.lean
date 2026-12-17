import WallImage

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {W : ℕ} {s x y : ℝ}

/-- Correction to the infinite-line diagonal by each reflected image. -/
theorem sinh_ratio (hx : 0 < x) (hy : 0 < y) :
    1 - exp (-(2*x)) - exp (-(2*y)) ≤ 2 * sinh x * sinh y / sinh (x+y) := by
  have he (t : ℝ) : 2 * sinh t = exp t * (1-exp (-(2*t))) := by
    rw [sinh_eq, mul_sub, ← exp_add, show t + -(2*t) = -t by ring]
    ring
  have h1 : 0 < sinh (x+y) := sinh_pos_iff.mpr (add_pos hx hy)
  have ha : 1 - exp (-(2*x)) - exp (-(2*y)) ≤
      (1-exp (-(2*x)))*(1-exp (-(2*y))) := by
    nlinarith [mul_pos (exp_pos (-(2*x))) (exp_pos (-(2*y)))]
  refine ha.trans ?_
  rw [le_div_iff₀ h1]
  have h2 : 2*sinh (x+y) ≤ exp (x+y) := by
    rw [sinh_eq]
    linarith [exp_pos (-(x+y))]
  have h3 : 0 ≤ (1-exp (-(2*x)))*(1-exp (-(2*y))) := mul_nonneg
    (sub_nonneg.mpr (exp_le_one_iff.mpr (by linarith)))
    (sub_nonneg.mpr (exp_le_one_iff.mpr (by linarith)))
  have h4 := mul_le_mul_of_nonneg_left h2 h3
  rw [exp_add] at h4
  linarith [congrArg₂ (· * ·) (he x) (he y)]

theorem sinh_eta_le (hs : 0 < s) : sinh (eta s) ≤ s * (1+s) := by
  rw [eta,sinh_two_mul,sinh_arsinh,cosh_arsinh,show 2*(s/2)=s by ring]
  apply mul_le_mul_of_nonneg_left _ hs.le
  rw [sqrt_le_iff]
  constructor <;> nlinarith

theorem mode_lower (hs : 0 < s) (i : Fin (W+1)) :
    1 / (2*s) ≤ kernel (s^2) i i + 1 +
      exp (-(eta s * clearance i)) / s := by
  have hi := coord_pos i
  have hj := sub_pos.mpr (coord_lt i)
  have he := eta_pos hs
  have hc : 0 < clearance i := lt_min hi hj
  have hp := sinh_ratio (mul_pos he hi) (mul_pos he hj)
  rw [← mul_add, add_sub_cancel] at hp
  have h1 : exp (-(2*(eta s * coord i))) ≤ exp (-(eta s * clearance i)) := by
    rw [exp_le_exp]
    nlinarith [show clearance i ≤ coord i from min_le_left _ _]
  have h2 : exp (-(2*(eta s * (width W-coord i)))) ≤ exp (-(eta s * clearance i)) := by
    rw [exp_le_exp]
    nlinarith [show clearance i ≤ width W - coord i from min_le_right _ _]
  have hk : 2*sinh (eta s)*kernel (s^2) i i =
      2 * sinh (eta s * coord i) * sinh (eta s * (width W - coord i)) /
      sinh (eta s * width W) := by
    rw [massive_mode hs, ansatz, min_self,max_self,mul_one]
    have hh := sinh_pos_iff.mpr he
    field_simp
  have hb := kernel_nonneg (sq_nonneg s) i i
  have h3 : 2*s*kernel (s^2) i i ≤ 1 := by
    have hu := mode_decay hs i i
    simp only [sub_self,abs_zero,mul_zero,neg_zero,exp_zero] at hu
    rw [mul_comm]
    exact (le_div_iff₀ (by positivity)).mp hu
  have h4 := mul_le_mul_of_nonneg_right (sinh_eta_le hs) hb
  rw [div_le_iff₀ (by positivity)]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h3 hs.le]

end Toda.Cylinder.Mode
