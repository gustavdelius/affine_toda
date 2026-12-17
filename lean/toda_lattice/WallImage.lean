import WallGreen

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ} {a P L : ℝ}

theorem image_log {x y d : ℝ} (hx : 0 < x) (hy : 0 < y) (hd : 0 < d) :
    log (max 1 (min x y / d)) / (2*π) ≤ log (1+4*x*y/d^2) / (4*π) := by
  have hm : 0 < max 1 (min x y / d) := by positivity
  have he : (max 1 (min x y / d))^2 ≤ 1+4*x*y/d^2 := by
    rcases le_total (min x y/d) 1 with h|h
    · rw [max_eq_left h, one_pow]
      exact le_add_of_nonneg_right (by positivity)
    rw [max_eq_right h, div_pow]
    apply le_add_of_nonneg_of_le zero_le_one
    apply div_le_div_of_nonneg_right _ (sq_nonneg _)
    rcases le_total x y with h|h
    · rw [min_eq_left h]; nlinarith
    · rw [min_eq_right h]; nlinarith
  have hh := log_le_log (pow_pos hm 2) he
  rw [log_pow, Nat.cast_ofNat] at hh
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [mul_le_mul_of_nonneg_right hh pi_pos.le]

/-- The wall estimate (G4). -/
theorem image_bound (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) :
    green T W x y ≤
      log (1 + 4 * wall a x * wall a y / (max (periodicDist a x y) a)^2) / (4*π)
        + (L/P + 8 + 1/(2*π)) :=
  (wall_bound ha ht hw x y).trans (add_le_add_left (image_log (wall_pos ha x) (wall_pos ha y)
    (ha.trans_le (le_max_right _ _))) _)

theorem clearance_ge (i : Fin (W+1)) : 1 ≤ clearance i := by
  have h : (i.val:ℝ) ≤ W := by exact_mod_cast Nat.le_of_lt_succ i.isLt
  unfold clearance coord width
  exact le_min (by simp) (by linarith)

/-- Upper half of (G3), with the factor two absorbed into the constant. -/
theorem diagonal_upper (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x : Site T W) :
    green T W x x ≤ log (clearance x.2) / (2*π) + (L/P + 8 + 1/(2*π)) := by
  have h := wall_bound ha ht hw x x
  rwa [periodicDist, dist_self, max_eq_right ha.le, min_self, wall,
    mul_div_cancel_right₀ _ ha.ne', max_eq_right (clearance_ge _)] at h

end Toda.Cylinder.Mode
