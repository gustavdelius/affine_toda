import FourierGreen
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W k : ℕ}

theorem angle_reflect (hk : k ≤ T+1) : angle T (T+1-k) = 2*π - angle T k := by
  unfold angle
  rw [Nat.cast_sub hk, Nat.cast_add, Nat.cast_one]
  field_simp

theorem term_reflect (hk : k ≤ T+1) (x y : Site T W) : term (T+1-k) y x = term k y x := by
  have hm : mass T (T+1-k) = mass T k := by
    rw [mass, mass, angle_reflect hk, show (2*π-angle T k)/2 = π-angle T k/2 by ring, sin_pi_sub]
  rw [term,term,hm,wave,wave,angle_reflect hk]
  rw [show (2 * π - angle T k) * ((x.1.val:ℝ) - y.1.val) =
    ((x.1.val:ℤ) - y.1.val : ℤ) * (2 * π) - angle T k * ((x.1.val:ℝ) - y.1.val) by
      push_cast; ring, cos_int_mul_two_pi_sub]

def part (x y : Site T W) (n : ℕ) :=
  ∑ k ∈ Ico 1 (n+1), term k y x / ((T:ℝ)+1)

theorem folded (x y : Site T W) :
    green T W x y = kernel 0 x.2 y.2 / ((T:ℝ)+1) +
      part x y (T/2) + part x y ((T+1)/2) := by
  have he :
      ∑ k ∈ Ico (T/2+1) (T+1), term k y x =
        ∑ k ∈ Ico 1 ((T+1)/2+1), term k y x := by
    apply sum_bij' (fun k _ => T+1-k) (fun k _ => T+1-k)
    · simp only [mem_Ico]; intros; omega
    · simp only [mem_Ico]; intros; omega
    · simp only [mem_Ico]; intros; omega
    · simp only [mem_Ico]; intros; omega
    · intro k hk
      exact (term_reflect (mem_Ico.mp hk).2.le x y).symm
  have h0 : term 0 y x = kernel 0 x.2 y.2 := by simp [term,wave,mass,angle]
  rw [expansion, ← sum_range_add_sum_Ico _ (by omega : T/2+1 ≤ T+1), he,
    ← sum_range_add_sum_Ico _ (by omega : 1 ≤ T/2+1), sum_range_one, h0,
    add_div, add_div, sum_div, sum_div]
  rfl

theorem half_angle (T k : ℕ) : angle T k / 2 = (k:ℝ)*π / ((T:ℝ)+1) := by
  unfold angle; ring

theorem low_angle (hk : 0 < k) (hu : k ≤ (T+1)/2) :
    0 < angle T k / 2 ∧ angle T k / 2 ≤ π/2 := by
  rw [half_angle]
  have h : (k:ℝ)*2 ≤ T+1 := by exact_mod_cast (show k*2 ≤ T+1 by omega)
  refine ⟨by positivity, (div_le_div_iff₀ (by positivity) (by positivity)).mpr ?_⟩
  linarith [mul_le_mul_of_nonneg_left h pi_pos.le]

end Toda.Cylinder.Mode
