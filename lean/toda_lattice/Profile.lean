import BallExit

open Real Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

def profile (b d : ℝ) := log (max 1 (b/d))/(2*π)

variable {b c d e : ℝ}

theorem profile_nonneg (b d : ℝ) : 0 ≤ profile b d :=
  div_nonneg (log_nonneg (le_max_left _ _)) (by positivity)

theorem profile_ratio (h : b/d ≤ c/e) : profile b d ≤ profile c e :=
  div_le_div_of_nonneg_right (log_le_log (lt_of_lt_of_le one_pos (le_max_left _ _))
    (max_le_max le_rfl h)) (by positivity)

theorem profile_mono (hb : 0 ≤ b) (h : b ≤ c) (he : 0 < e) (hd : e ≤ d) :
    profile b d ≤ profile c e := profile_ratio (div_le_div₀ (hb.trans h) h he hd)

theorem profile_cut (hc : 0 < c) (hd : 0 < d) :
    profile b d ≤ profile b c + profile c d := by
  unfold profile
  rw [← add_div, ← log_mul (by positivity) (by positivity)]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply log_le_log (by positivity)
  refine max_le (one_le_mul_of_one_le_of_one_le (le_max_left _ _) (le_max_left _ _)) ?_
  rw [show b/d = b/c*(c/d) by field_simp]
  exact mul_le_mul (le_max_right _ _) (le_max_right _ _) (by positivity) (by positivity)

theorem profile_zero (hd : 0 < d) (h : b ≤ d) : profile b d = 0 := by
  rw [profile, max_eq_left ((div_le_one hd).mpr h), log_one, zero_div]

theorem profile_split (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (he : d ≤ c) :
    profile (min c b) d + profile b c = profile b d := by
  rcases le_total b c with h|h
  · rw [min_eq_right h, profile_zero hc h, add_zero]
  rw [min_eq_left h,profile,profile,profile,max_eq_right ((one_le_div hd).mpr he),
    max_eq_right ((one_le_div hc).mpr h),max_eq_right ((one_le_div hd).mpr (he.trans h)),
    ← add_div, ← log_mul (by positivity) (by positivity)]
  congr 2
  field_simp

variable {T W : ℕ} {a P L : ℝ}

def upperCost (P L : ℝ) := L/P + 8 + 1/(2*π)

theorem upperCost_nonneg (hp : 0 < P) (hl : 0 < L) : 0 ≤ upperCost P L := by
  unfold upperCost; positivity

theorem wall_le (ha : 0 < a) (hw : ((W:ℝ)+2)*a = L) (x : Site T W) : wall a x ≤ L := by
  rw [wall, ← hw]
  exact mul_le_mul_of_nonneg_right ((min_le_left _ _).trans (coord_lt x.2).le) ha.le

theorem global_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) :
    profile (wall a x) (max (periodicDist a x y) a) ≤
      green T W x y + lowerCost + profile L P := by
  have hp : 0 < P := by rw [← ht]; positivity
  have hd : 0 < max (periodicDist a x y) a := ha.trans_le (le_max_right _ _)
  rcases le_total (wall a x) P with h|h
  · exact (sub_le_iff_le_add.mp (wall_lower ha ht x y le_rfl h)).trans
      (le_add_of_nonneg_right (profile_nonneg _ _))
  have hh := sub_le_iff_le_add.mp (wall_lower ha ht x y h le_rfl)
  refine (profile_cut hp hd).trans ?_
  rw [add_comm]
  exact add_le_add hh (profile_mono (wall_pos ha x).le (wall_le ha hw x) hp le_rfl)

end Toda.Cylinder.Mode
