import TimeTail

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ}

theorem spatial_exp {s : ℝ} (hs : 0 < s) (i j : Fin (W+1)) :
    |coord i - coord j| * exp (-(eta s * |coord i - coord j|)) ≤ 1 / s := by
  have hd : ∃ n : ℕ, |coord i - coord j| = n := by
    unfold coord
    rw [add_sub_add_right_eq_sub]
    rcases le_total i.val j.val with h|h
    · exact ⟨j.val - i.val, by rw [abs_of_nonpos (sub_nonpos.mpr (by exact_mod_cast h)),
        Nat.cast_sub h, neg_sub]⟩
    · exact ⟨i.val - j.val, by rw [abs_of_nonneg (sub_nonneg.mpr (by exact_mod_cast h)),
        Nat.cast_sub h]⟩
  obtain ⟨n,hn⟩ := hd
  have he : 1+s ≤ exp (eta s) := by
    have h1 := sinh_eta_ge hs
    have h2 := one_le_cosh (eta s)
    rw [sinh_eq] at h1
    rw [cosh_eq] at h2
    linarith
  rw [hn, exp_neg, ← div_eq_mul_inv, div_le_div_iff₀ (by positivity) hs, mul_comm (eta s),
    Real.exp_nat_mul, one_mul]
  exact (le_add_of_nonneg_left zero_le_one).trans ((one_add_mul_le_pow (by linarith :
    -2 ≤ s) n).trans (pow_le_pow_left₀ (by positivity) he n))

theorem spatial_term (x y : Site T W) {k : ℕ} (hl : 0 < k) (hu : k ≤ (T+1)/2) :
    |coord x.2 - coord y.2| * |term k y x / ((T:ℝ)+1)| ≤
      ((T:ℝ)+1) * (1/(k:ℝ) - 1/(k+1)) := by
  let d := |coord x.2 - coord y.2|
  let s := mass T k
  have hs : 0 < s := mass_pos hl hu
  have hd : 0 ≤ d := abs_nonneg _
  have hk : (1:ℝ) ≤ k := by exact_mod_cast hl
  have hp : 0 < (T:ℝ)+1 := by positivity
  have he : |term k y x| ≤ exp (-(eta s * d)) / (2*s) := by
    rw [term, abs_mul, abs_of_nonneg (kernel_nonneg (sq_nonneg _) _ _)]
    exact (mul_le_of_le_one_left (kernel_nonneg (sq_nonneg _) _ _)
      (abs_cos_le_one _)).trans (mode_decay hs _ _)
  rw [abs_div, abs_of_pos hp, ← mul_div_assoc]
  have h1 := mul_le_mul_of_nonneg_left he hd
  rw [← mul_div_assoc] at h1
  refine (div_le_div_of_nonneg_right (h1.trans
    (div_le_div_of_nonneg_right (spatial_exp hs x.2 y.2) (by positivity))) hp.le).trans ?_
  have hm : 4*k ≤ s*((T:ℝ)+1) := (div_le_iff₀ hp).mp (mass_lower hl hu)
  have hsq := pow_le_pow_left₀ (by positivity) hm 2
  have hh : (k:ℝ)*(k+1) ≤ 2*k^2 := by nlinarith
  field_simp
  nlinarith

theorem space_tail (x y : Site T W) {a b : ℕ} (hl : 0 < a) (hab : a < b)
    (hu : b ≤ (T+1)/2+1) :
    |coord x.2 - coord y.2| * |∑ k ∈ Ico a b, term k y x / ((T:ℝ)+1)| ≤
      ((T:ℝ)+1) / a := by
  refine (mul_le_mul_of_nonneg_left (abs_sum_le_sum_abs _ _) (abs_nonneg _)).trans ?_
  rw [mul_sum]
  let f := fun k : ℕ => -(1/(k:ℝ))
  calc
    _ ≤ ∑ k ∈ Ico a b, ((T:ℝ)+1) * (f (k+1)-f k) := by
      apply sum_le_sum
      intro k hk
      obtain ⟨h1,h2⟩ := mem_Ico.mp hk
      simpa only [f, Nat.cast_succ, neg_sub_neg] using
        spatial_term x y (hl.trans_le h1) (by omega : k ≤ (T+1)/2)
    _ ≤ _ := by
      rw [← mul_sum, sum_Ico_sub f hab.le]
      unfold f
      rw [neg_sub_neg, mul_sub, mul_one_div]
      exact sub_le_self _ (by positivity)

end Toda.Cylinder.Mode
