import Gradient

open Real Finset Toda.NN Toda.NN.Grid
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W k : ℕ} {a P : ℝ}

theorem time_error (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (hl : 0 < k) (hu : k ≤ (T+1)/2) :
    (1-wave k x.1 y.1) * amplitude x y k ≤ (π/4)*periodicDist a x y/P := by
  have hp : 0 < P := by rw [← ht]; positivity
  let t := dist (center P a x).1 (center P a y).1
  have hn : 0 ≤ t := dist_nonneg
  have hd : t ≤ periodicDist a x y := by
    rw [← center_distance ht, distance]
    exact le_sqrt_of_sq_le (le_add_of_nonneg_right (sq_nonneg _))
  have hw : 1-wave k x.1 y.1 ≤ freq P k * periodicDist a x y := by
    rw [wave_scaled ha ht]
    have hf : 0 ≤ freq P k := by unfold freq; positivity
    have he := abs_cos_sub_cos_le 0 (freq P k * t)
    rw [cos_zero, zero_sub, abs_neg, abs_of_nonneg (mul_nonneg hf hn)] at he
    exact (le_abs_self _).trans (he.trans (mul_le_mul_of_nonneg_left hd hf))
  have h0 : 0 ≤ amplitude x y k := div_nonneg (kernel_nonneg (sq_nonneg _) _ _) (by positivity)
  refine (mul_le_mul hw (amplitude_bound x y hl hu) h0 (mul_nonneg
    (by unfold freq; positivity) (hn.trans hd))).trans_eq ?_
  unfold freq
  field_simp; ring

theorem term_error (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (hl : 0 < k) (hu : k ≤ (T+1)/2) :
    amplitude x x k - term k y x / ((T:ℝ)+1) ≤ (1+π/4)*periodicDist a x y/P := by
  have hp : 0 < P := by rw [← ht]; positivity
  have hd : |coord x.2 - coord y.2| * a ≤ periodicDist a x y := by
    rw [← center_distance ht, distance, show |coord x.2 - coord y.2| * a = dist (center P a x).2 (center P a y).2 by
      rw [Real.dist_eq]; change _ = |coord x.2*a-coord y.2*a|
      rw [← sub_mul, abs_mul, abs_of_pos ha]]
    exact le_sqrt_of_sq_le (le_add_of_nonneg_left (sq_nonneg _))
  have hh : amplitude x x k - amplitude x y k ≤ periodicDist a x y/P := by
    unfold amplitude
    rw [← sub_div, ← ht, ← mul_div_mul_right _ _ ha.ne']
    exact div_le_div_of_nonneg_right
      ((mul_le_mul_of_nonneg_right (kernel_gradient (mass_pos hl hu) x.2 y.2) ha.le).trans hd)
      (by positivity)
  have he := time_error ha ht x y hl hu
  rw [term, mul_div_assoc]
  change amplitude x x k - wave k x.1 y.1 * amplitude x y k ≤ _
  rw [add_mul, one_mul, add_div]
  linarith

theorem low_error (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (n : ℕ) (hn : n ≤ (T+1)/2) (hd : (n:ℝ)*periodicDist a x y ≤ P) :
    part x x n - part x y n ≤ 1+π/4 := by
  have hp : 0 < P := by rw [← ht]; positivity
  rw [diagonal_part, part, ← sum_sub_distrib]
  calc
    _ ≤ ∑ _k ∈ Ico 1 (n+1), (1+π/4)*periodicDist a x y/P := by
      apply sum_le_sum
      intro k hk
      obtain ⟨h1,h2⟩ := mem_Ico.mp hk
      exact term_error ha ht x y (by omega) (by omega)
    _ ≤ _ := by
      rw [sum_const, Nat.card_Ico, Nat.add_sub_cancel, nsmul_eq_mul, ← mul_div_assoc]
      apply (div_le_iff₀ hp).mpr
      linarith [mul_le_mul_of_nonneg_left hd (by positivity : 0 ≤ 1+π/4)]

end Toda.Cylinder.Mode
