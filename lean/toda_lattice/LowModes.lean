import FoldModes
import Mathlib.NumberTheory.Harmonic.Bounds
import Mathlib.Analysis.Real.Pi.Bounds

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W k : ℕ}

theorem mass_lower (hk : 0 < k) (hu : k ≤ (T+1)/2) :
    4*k / ((T:ℝ)+1) ≤ mass T k := by
  obtain ⟨hl,hh⟩ := low_angle hk hu
  have h := mul_le_sin hl.le hh
  rw [mass]
  refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_left h (by norm_num : (0:ℝ) ≤ 2))
  rw [half_angle]
  field_simp
  ring

theorem mass_pos (hk : 0 < k) (hu : k ≤ (T+1)/2) : 0 < mass T k :=
  lt_of_lt_of_le (by positivity) (mass_lower hk hu)

theorem sin_correction {x : ℝ} (hx : 0 < x) (hu : x ≤ π/2) :
    1 / (4 * sin x) ≤ 1 / (4*x) + 1 := by
  have he := mul_le_sin hx.le hu
  have hp : x/2 ≤ sin x :=
    le_trans (by rw [div_eq_mul_one_div, mul_comm]; apply mul_le_mul_of_nonneg_right _ hx.le; rw [div_le_div_iff₀ (by norm_num) pi_pos]; linarith [pi_lt_four]) he
  have hs : 0 < sin x := (half_pos hx).trans_le hp
  have h2 : x ≤ 2 := by linarith [pi_lt_four]
  field_simp
  nlinarith [sin_gt_sub_cube hx, mul_le_mul_of_nonneg_left h2 (sq_nonneg x),
    mul_le_mul_of_nonneg_left hp hx.le]

theorem low_kernel (hk : 0 < k) (hu : k ≤ (T+1)/2) (i j : Fin (W+1)) :
    kernel ((mass T k)^2) i j / ((T:ℝ)+1) ≤
      (k:ℝ)⁻¹ / (4*π) + 1 / ((T:ℝ)+1) := by
  have hs := mass_pos hk hu
  obtain ⟨hl,hh⟩ := low_angle hk hu
  have h := mode_decay hs i j
  have he := exp_le_one_iff.mpr (neg_nonpos.mpr
    (mul_nonneg (eta_pos hs).le (abs_nonneg (coord i - coord j))))
  have hb := h.trans (div_le_div_of_nonneg_right he (by positivity))
  rw [mass, ← mul_assoc, show (2:ℝ)*2=4 by norm_num] at hb
  refine (div_le_div_of_nonneg_right (hb.trans (sin_correction hl hh))
    (by positivity : 0 ≤ (T:ℝ)+1)).trans_eq ?_
  rw [half_angle]
  field_simp

theorem low_sum (x y : Site T W) {n : ℕ} (hn : n ≤ (T+1)/2)
    {A : ℝ} (hA : 1 ≤ A) (ha : (n:ℝ) ≤ A) :
    part x y n ≤ (1 + log A) / (4*π) + 1 := by
  have he : ∑ k ∈ Ico 1 (n+1), (k:ℝ)⁻¹ ≤ 1 + log A := by
    have hu : Ico 1 (n+1) = Icc 1 n := by ext; simp
    rw [hu]
    have h := harmonic_le_one_add_log n
    simp only [harmonic_eq_sum_Icc, Rat.cast_sum, Rat.cast_inv, Rat.cast_natCast] at h
    by_cases hh : n = 0
    · subst n; simpa using (by linarith [log_nonneg hA] : (0:ℝ) ≤ 1 + log A)
    exact h.trans (add_le_add_right (log_le_log (by positivity) ha) _)
  calc
    _ ≤ ∑ k ∈ Ico 1 (n+1), ((k:ℝ)⁻¹ / (4*π) + 1 / ((T:ℝ)+1)) := by
      apply sum_le_sum
      intro k hk
      obtain ⟨hl,hr⟩ := mem_Ico.mp hk
      refine le_trans ?_ (low_kernel hl (by omega : k ≤ (T+1)/2) x.2 y.2)
      unfold term
      exact div_le_div_of_nonneg_right
        (mul_le_of_le_one_left (kernel_nonneg (sq_nonneg _) _ _) (cos_le_one _)) (by positivity)
    _ ≤ _ := by
      rw [sum_add_distrib, ← sum_div, sum_const, Nat.card_Ico, Nat.add_sub_cancel,
        nsmul_eq_mul, ← mul_div_assoc, mul_one]
      exact add_le_add (div_le_div_of_nonneg_right he (by positivity))
        ((div_le_one (by positivity)).mpr (by exact_mod_cast (show n ≤ T+1 by omega)))

end Toda.Cylinder.Mode
