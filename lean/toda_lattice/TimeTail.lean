import LowModes

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

theorem abel (f : ℕ → ℝ) (θ : ℝ) {a b : ℕ} (hab : a < b)
    (hp : ∀ k ∈ Ico a b, 0 ≤ f k)
    (hm : ∀ k, a ≤ k → k+1 < b → f (k+1) ≤ f k) :
    |sin (θ/2)| * |∑ k ∈ Ico a b, cos (k*θ) * f k| ≤ f a := by
  let g := fun k : ℕ => sin (k*θ-θ/2)
  have step (k : ℕ) : 2 * sin (θ/2) * cos (k*θ) = g (k+1) - g k := by
    unfold g
    rw [Nat.cast_succ, show ((k:ℝ)+1)*θ-θ/2=k*θ+θ/2 by ring, sin_add, sin_sub]
    ring
  have aux (i : ℕ) (hi : i ≤ b) : a ≤ i → i < b →
      |2 * sin (θ/2) * (∑ k ∈ Ico i b, cos (k*θ)*f k) + g i * f i| ≤ f i := by
    induction hi using Nat.decreasingInduction with
    | self => omega
    | of_succ k h ih =>
      intro hl _
      have hk := hp k (mem_Ico.mpr ⟨hl,h⟩)
      rw [sum_eq_sum_Ico_succ_bot h, mul_add, ← mul_assoc, step]
      by_cases he : k+1 = b
      · rw [he, Ico_self, sum_empty, mul_zero, add_zero, sub_mul, sub_add_cancel,
          abs_mul, abs_of_nonneg hk]
        exact mul_le_of_le_one_left hk (abs_sin_le_one _)
      have hh := hm k hl (by omega)
      have h1 := abs_le.mp (ih (by omega) (by omega))
      have h2 : |g (k+1) * (f k - f (k+1))| ≤ f k - f (k+1) := by
        rw [abs_mul, abs_of_nonneg (sub_nonneg.mpr hh)]
        exact mul_le_of_le_one_left (sub_nonneg.mpr hh) (abs_sin_le_one _)
      rw [abs_le] at h2 ⊢
      constructor <;> linarith
  have h := aux a hab.le le_rfl hab
  have ht : |g a * f a| ≤ f a := by
    have h0 := hp a (mem_Ico.mpr ⟨le_rfl,hab⟩)
    rw [abs_mul, abs_of_nonneg h0]
    exact mul_le_of_le_one_left h0 (abs_sin_le_one _)
  have he := abs_le.mp h
  have he' := abs_le.mp ht
  rw [← abs_mul, abs_le]
  constructor <;> linarith

variable {T W : ℕ}

def amplitude (x y : Site T W) (k : ℕ) :=
  kernel ((mass T k)^2) x.2 y.2 / ((T:ℝ)+1)

theorem amplitude_anti (x y : Site T W) (k : ℕ) (hl : 0 < k) (hh : k+1 ≤ (T+1)/2) :
    amplitude x y (k+1) ≤ amplitude x y k := by
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply kernel_antitone (sq_nonneg _)
  apply pow_le_pow_left₀ (mass_pos hl (by omega : k ≤ (T+1)/2)).le
  apply mul_le_mul_of_nonneg_left _ (by norm_num : (0:ℝ) ≤ 2)
  apply sin_le_sin_of_le_of_le_pi_div_two _ (low_angle (by omega) hh).2
  · rw [half_angle, half_angle]
    gcongr
    omega
  · linarith [(low_angle hl (by omega : k ≤ (T+1)/2)).1, pi_pos]

theorem amplitude_bound (x y : Site T W) {k : ℕ} (hl : 0 < k) (hh : k ≤ (T+1)/2) :
    amplitude x y k ≤ 1 / (8 * (k:ℝ)) := by
  have hs := mass_pos hl hh
  have he := exp_le_one_iff.mpr (neg_nonpos.mpr
    (mul_nonneg (eta_pos hs).le (abs_nonneg (coord x.2 - coord y.2))))
  refine (div_le_div_of_nonneg_right ((mode_decay hs x.2 y.2).trans
    (div_le_div_of_nonneg_right he (by positivity))) (by positivity : 0 ≤ (T:ℝ)+1)).trans ?_
  rw [div_div]
  apply one_div_le_one_div_of_le (by positivity)
  linarith [(div_le_iff₀ (by positivity : 0 < (T:ℝ)+1)).mp (mass_lower hl hh)]

theorem time_tail (x y : Site T W) {a b : ℕ} (hl : 0 < a) (hab : a < b)
    (hu : b ≤ (T+1)/2+1) :
    |sin (phase x.1 y.1 / 2)| * |∑ k ∈ Ico a b, term k y x / ((T:ℝ)+1)| ≤
      1 / (8 * (a:ℝ)) := by
  simp only [term, wave_eq, mul_div_assoc]
  refine (abel (amplitude x y) _ hab ?_ ?_).trans (amplitude_bound x y hl (by omega))
  · exact fun k _ => div_nonneg (kernel_nonneg (sq_nonneg _) _ _) (by positivity)
  · exact fun k hk hk' => amplitude_anti x y k (by omega) (by omega)

end Toda.Cylinder.Mode
