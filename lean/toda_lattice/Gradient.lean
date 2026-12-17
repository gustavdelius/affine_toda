import DiagonalGreen

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {W : ℕ} {s x y z : ℝ}

theorem sinh_increment (hx : 0 ≤ x) (h : x ≤ y) :
    sinh y - sinh x ≤ exp y * (y-x) := by
  have hc := cosh_le_cosh.mpr (show |x| ≤ |y| by
    rw [abs_of_nonneg hx, abs_of_nonneg (hx.trans h)]; exact h)
  have he := mul_le_mul_of_nonneg_left (add_one_le_exp (x-y)) (exp_pos y).le
  rw [← exp_add, show y+(x-y)=x by ring] at he
  have hid (u : ℝ) : cosh u + sinh u = exp u := by rw [cosh_eq,sinh_eq]; ring
  linarith [hid x,hid y]

theorem sinh_gradient (hs : 0 < s) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) (h : x ≤ y) :
    sinh (s*z) * (sinh (s*y) - sinh (s*x)) ≤
      (y-x) * (sinh s * sinh (s*(z+y))) := by
  have he : sinh (s*z) * exp (s*y) ≤ sinh (s*(z+y)) := by
    have he : exp (s*y) = cosh (s*y) + sinh (s*y) := by rw [cosh_eq,sinh_eq]; ring
    rw [he, mul_add, mul_add s, sinh_add]
    apply add_le_add_right
    apply mul_le_mul_of_nonneg_right _ (sinh_nonneg_iff.mpr (by positivity))
    rw [sinh_eq,cosh_eq]
    linarith [exp_pos (-(s*z))]
  have hi := sinh_increment (mul_pos hs hx).le (mul_le_mul_of_nonneg_left h hs.le)
  rw [← mul_sub] at hi
  refine (mul_le_mul_of_nonneg_left hi (sinh_nonneg_iff.mpr (by positivity))).trans ?_
  rw [← mul_assoc, mul_comm _ (s*(y-x)), mul_comm s (y-x), mul_assoc]
  apply mul_le_mul_of_nonneg_left _ (sub_nonneg.mpr h)
  exact mul_le_mul (self_le_sinh_iff.mpr hs.le) he
    (mul_nonneg (sinh_nonneg_iff.mpr (by positivity)) (exp_pos _).le)
    (sinh_nonneg_iff.mpr hs.le)

theorem kernel_gradient (hs : 0 < s) (i j : Fin (W+1)) :
    kernel (s^2) i i - kernel (s^2) i j ≤ |coord i - coord j| := by
  have he := eta_pos hs
  have hw : 0 < width W := by unfold width; positivity
  rw [massive_mode hs, massive_mode hs]
  simp only [ansatz, min_self, max_self, mul_one, ← sub_div]
  apply (div_le_iff₀ (mul_pos (sinh_pos_iff.mpr he) (sinh_pos_iff.mpr (mul_pos he hw)))).mpr
  rcases le_total (coord i) (coord j) with h|h
  · rw [min_eq_left h, max_eq_right h, ← mul_sub, abs_sub_comm, abs_of_nonneg (sub_nonneg.mpr h)]
    have hh := sinh_gradient he (sub_pos.mpr (coord_lt j)) (sub_pos.mpr (coord_lt i))
      (coord_pos i) (by linarith)
    rwa [show width W - coord i - (width W - coord j) = coord j - coord i by ring,
      add_sub_cancel] at hh
  rw [min_eq_right h, max_eq_left h, ← sub_mul, mul_comm (_ - _), abs_of_nonneg (sub_nonneg.mpr h)]
  have hh := sinh_gradient he (coord_pos j) (coord_pos i) (sub_pos.mpr (coord_lt i)) h
  rwa [sub_add_cancel] at hh

end Toda.Cylinder.Mode
