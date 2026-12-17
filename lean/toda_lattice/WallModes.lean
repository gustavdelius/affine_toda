import WickSeries

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ} {a P : ℝ}

def clearance (i : Fin (W+1)) := min (coord i) (width W - coord i)
def wall (a : ℝ) (x : Site T W) := clearance x.2 * a

theorem wall_pos (ha : 0 < a) (x : Site T W) : 0 < wall a x :=
  mul_pos (lt_min (coord_pos _) (sub_pos.mpr (coord_lt _))) ha

theorem kernel_wall (s : ℝ) (i j : Fin (W+1)) :
    kernel (s^2) i j ≤ min (clearance i) (clearance j) := by
  refine (kernel_antitone le_rfl (sq_nonneg s) i j).trans ?_
  have he : 0 < width W := by unfold width; positivity
  rw [zero_mode]
  have h1 : min (coord i) (coord j) * (width W - max (coord i) (coord j)) / width W ≤
      min (coord i) (coord j) := by
    rw [div_le_iff₀ he]
    exact mul_le_mul_of_nonneg_left (sub_le_self _
      ((coord_pos i).le.trans (le_max_left _ _))) (le_min (coord_pos i).le (coord_pos j).le)
  have h2 : min (coord i) (coord j) * (width W - max (coord i) (coord j)) / width W ≤
      width W - max (coord i) (coord j) := by
    rw [div_le_iff₀ he, mul_comm _ (width W)]
    exact mul_le_mul_of_nonneg_right ((min_le_left _ _).trans (coord_lt i).le)
      (sub_nonneg.mpr (max_lt (coord_lt i) (coord_lt j)).le)
  exact le_min (le_min (h1.trans (min_le_left _ _))
    (h2.trans (sub_le_sub_left (le_max_left _ _) _))) (le_min (h1.trans (min_le_right _ _))
    (h2.trans (sub_le_sub_left (le_max_right _ _) _)))

theorem wall_sum (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (n : ℕ) (hn : (n:ℝ) ≤ P / min (wall a x) (wall a y)) :
    part x y n ≤ 1 := by
  have hm : 0 < min (wall a x) (wall a y) := lt_min (wall_pos ha x) (wall_pos ha y)
  rw [le_div_iff₀ hm, ← ht, wall, wall, ← min_mul_of_nonneg _ _ ha.le, ← mul_assoc] at hn
  calc
    _ ≤ ∑ _k ∈ Ico 1 (n+1), min (clearance x.2) (clearance y.2) / ((T:ℝ)+1) := by
      apply sum_le_sum
      intro k _
      exact div_le_div_of_nonneg_right
        ((mul_le_of_le_one_left (kernel_nonneg (sq_nonneg _) _ _)
          (cos_le_one _)).trans (kernel_wall _ _ _)) (by positivity)
    _ ≤ _ := by
      rw [sum_const, Nat.card_Ico, Nat.add_sub_cancel, nsmul_eq_mul, ← mul_div_assoc,
        div_le_one (by positivity)]
      exact le_of_mul_le_mul_right hn ha

theorem band (x y : Site T W) {m n : ℕ} (hm : m < n) (hn : n ≤ (T+1)/2) :
    part x y n ≤ part x y m + (1 + log ((n:ℝ)/(m+1))) / (4*π) + 1 := by
  have hsum : (∑ k ∈ Ico (m+1) (n+1), (k:ℝ)⁻¹) ≤ 1 + log ((n:ℝ)/(m+1)) := by
    have h1 := harmonic_le_one_add_log n
    have h2 := log_add_one_le_harmonic m
    have he (k : ℕ) : Icc 1 k = Ico 1 (k+1) := by ext; simp
    simp only [harmonic_eq_sum_Icc, Rat.cast_sum, Rat.cast_inv, Rat.cast_natCast, he,
      Nat.cast_succ] at h1 h2
    rw [← sum_Ico_consecutive _ (by omega : 1 ≤ m+1) (by omega : m+1 ≤ n+1)] at h1
    have hn0 : 0 < n := by omega
    rw [log_div (by positivity) (by positivity)]
    linarith
  unfold part
  rw [← sum_Ico_consecutive _ (by omega : 1 ≤ m+1) (by omega : m+1 ≤ n+1), add_assoc]
  apply add_le_add_right
  calc
    _ ≤ ∑ k ∈ Ico (m+1) (n+1), ((k:ℝ)⁻¹ / (4*π) + 1 / ((T:ℝ)+1)) := by
      apply sum_le_sum
      intro k hk
      obtain ⟨hl,hr⟩ := mem_Ico.mp hk
      refine le_trans ?_ (low_kernel (by omega : 0 < k) (by omega : k ≤ (T+1)/2) x.2 y.2)
      unfold term
      exact div_le_div_of_nonneg_right
        (mul_le_of_le_one_left (kernel_nonneg (sq_nonneg _) _ _) (cos_le_one _)) (by positivity)
    _ ≤ _ := by
      rw [sum_add_distrib, ← sum_div, sum_const, Nat.card_Ico, nsmul_eq_mul, ← mul_div_assoc, mul_one]
      exact add_le_add (div_le_div_of_nonneg_right hsum (by positivity))
        ((div_le_one (by positivity)).mpr (by exact_mod_cast (show n+1-(m+1) ≤ T+1 by omega)))

end Toda.Cylinder.Mode
