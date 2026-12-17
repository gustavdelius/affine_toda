import DirichletMode

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {W : ℕ} {s x y d : ℝ}

theorem sinh_product (hx : 0 < x) (hy : 0 < y) (hd : 0 ≤ d) :
    2 * sinh x * sinh y * exp d ≤ sinh (x+y+d) := by
  have h (u : ℝ) : sinh u ≤ cosh u := by
    rw [sinh_eq, cosh_eq]
    linarith [exp_pos (-u)]
  have ha : 2 * sinh x * sinh y ≤ sinh (x+y) := by
    rw [sinh_add]
    linarith [mul_le_mul_of_nonneg_left (h y) (sinh_pos_iff.mpr hx).le,
      mul_le_mul_of_nonneg_right (h x) (sinh_pos_iff.mpr hy).le]
  refine (mul_le_mul_of_nonneg_right ha (exp_pos d).le).trans ?_
  have he : exp d = cosh d + sinh d := by rw [cosh_eq, sinh_eq]; ring
  rw [he, mul_add, sinh_add (x+y) d]
  exact add_le_add_right (mul_le_mul_of_nonneg_right (h _) (sinh_nonneg_iff.mpr hd)) _

theorem sinh_eta_ge (hs : 0 < s) : s ≤ sinh (eta s) := by
  rw [eta, sinh_two_mul, sinh_arsinh, show 2*(s/2)=s by ring]
  exact le_mul_of_one_le_right hs.le (one_le_cosh _)

theorem mode_decay (hs : 0 < s) (i j : Fin (W+1)) :
    kernel (s^2) i j ≤ exp (-(eta s * |coord i - coord j|)) / (2*s) := by
  let x := eta s * min (coord i) (coord j)
  let y := eta s * (width W - max (coord i) (coord j))
  let d := eta s * |coord i - coord j|
  have he := eta_pos hs
  have hx : 0 < x := mul_pos he (lt_min (coord_pos i) (coord_pos j))
  have hy : 0 < y := mul_pos he (sub_pos.mpr (max_lt (coord_lt i) (coord_lt j)))
  have hd : 0 ≤ d := mul_nonneg he.le (abs_nonneg _)
  have hw : x+y+d = eta s * width W := by
    unfold x y d
    rcases le_total (coord i) (coord j) with h | h
    · rw [abs_of_nonpos (sub_nonpos.mpr h), min_eq_left h,max_eq_right h]
      ring
    · rw [abs_of_nonneg (sub_nonneg.mpr h), min_eq_right h,max_eq_left h]
      ring
  rw [massive_mode hs, ansatz, mul_one, ← hw]
  change sinh x * sinh y / (sinh (eta s)*sinh (x+y+d)) ≤ exp (-d) / (2*s)
  have h1 := sinh_pos_iff.mpr he
  have h2 := sinh_pos_iff.mpr (show 0 < x+y+d by positivity)
  rw [exp_neg, ← one_div, div_div, div_le_div_iff₀ (by positivity) (by positivity)]
  have hh := mul_le_mul (sinh_eta_ge hs) (sinh_product hx hy hd)
    (by have := sinh_pos_iff.mpr hx; have := sinh_pos_iff.mpr hy; positivity) h1.le
  linarith

theorem zero_bound (i j : Fin (W+1)) : kernel 0 i j ≤ width W := by
  have hw : 0 < width W := by unfold width; positivity
  rw [zero_mode, div_le_iff₀ hw]
  exact mul_le_mul ((min_le_left _ _).trans (coord_lt i).le)
    (sub_le_self _ ((coord_pos i).le.trans (le_max_left _ _)))
    (sub_nonneg.mpr (max_lt (coord_lt i) (coord_lt j)).le) hw.le

end Toda.Cylinder.Mode
