import ModeLower

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W k : ℕ} {s : ℝ}

theorem wall_exp (hs : 0 < s) (i : Fin (W+1)) :
    clearance i * exp (-(eta s * clearance i)) ≤ 1 / s := by
  have hd : ∃ n : ℕ, clearance i = n := by
    unfold clearance coord width
    rcases le_total ((i.val:ℝ)+1) ((W:ℝ)+2-(i.val+1)) with h|h
    · exact ⟨i.val+1,by rw [min_eq_left h, Nat.cast_succ]⟩
    · exact ⟨W+1-i.val,by rw [min_eq_right h, Nat.cast_sub i.isLt.le, Nat.cast_succ]; ring⟩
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

theorem diagonal_error (x : Site T W) (hl : 0 < k) (hu : k ≤ (T+1)/2) :
    clearance x.2 * ((k:ℝ)⁻¹/(4*π) - 1/((T:ℝ)+1) - amplitude x x k) ≤
      ((T:ℝ)+1) * (1/(k:ℝ) - 1/(k+1)) := by
  let s := mass T k
  let d := clearance x.2
  let N := (T:ℝ)+1
  have hs : 0 < s := mass_pos hl hu
  have hd : 0 < d := lt_of_lt_of_le one_pos (clearance_ge _)
  have hk : (1:ℝ) ≤ k := by exact_mod_cast hl
  have hp : 0 < N := by unfold N; positivity
  have he : (k:ℝ)⁻¹/(4*π) ≤ 1/(2*s)/N := by
    have hh := sin_le (low_angle hl hu).1.le
    rw [half_angle] at hh
    have h : s*N ≤ 2*((k:ℝ)*π) := by
      unfold s mass N
      rw [half_angle, mul_assoc]
      linarith [(le_div_iff₀ (by positivity : 0 < (T:ℝ)+1)).mp hh]
    field_simp
    linarith
  have hf : (k:ℝ)⁻¹/(4*π) - 1/N - amplitude x x k ≤ exp (-(eta s*d)) / s / N := by
    change _ - _ - kernel (s^2) x.2 x.2 / N ≤ _
    rw [sub_le_iff_le_add, sub_le_iff_le_add, ← add_div, ← add_div]
    exact he.trans (div_le_div_of_nonneg_right (by linarith [mode_lower hs x.2]) hp.le)
  refine (mul_le_mul_of_nonneg_left hf hd.le).trans ?_
  rw [← mul_div_assoc, ← mul_div_assoc]
  refine (div_le_div_of_nonneg_right
    (div_le_div_of_nonneg_right (wall_exp hs x.2) hs.le) hp.le).trans ?_
  have hm : 4*k ≤ s*N := (div_le_iff₀ hp).mp (mass_lower hl hu)
  have hsq := pow_le_pow_left₀ (by positivity) hm 2
  change _ ≤ N * _
  field_simp
  nlinarith

end Toda.Cylinder.Mode
