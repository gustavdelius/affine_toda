import Overlap
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

open Set MeasureTheory Real
set_option autoImplicit false
noncomputable section
namespace Toda.Scales

variable {b d C t x : ℝ}

def gap (d C : ℝ) := min (d-C) d

theorem power_bound (hb : 0 < b) (hx : 0 < x) (ht : x ≤ t) (d C : ℝ) :
    x ^ (d-1) * (max x b) ^ (-C) ≤
      x ^ (gap d C - 1) * (t ^ (d-gap d C) * (max t b) ^ (-C)) := by
  have hu := hx.trans_le ht
  have h1 : 0 < max x b := by positivity
  have h2 : 0 < max t b := by positivity
  by_cases hc : 0 ≤ C
  · have he : gap d C = d-C := min_eq_left (by linarith)
    have hh : x / max x b ≤ t / max t b := by
      rw [div_le_div_iff₀ h1 h2]
      rcases le_total t b with h | h
      · rw [max_eq_right h, max_eq_right (ht.trans h)]
        exact mul_le_mul_of_nonneg_right ht hb.le
      · rw [max_eq_left h, mul_comm x t]
        exact mul_le_mul_of_nonneg_left (le_max_left _ _) hu.le
    have hk := Real.rpow_le_rpow (by positivity) hh hc
    rw [div_rpow hx.le h1.le, div_rpow hu.le h2.le, div_eq_mul_inv, div_eq_mul_inv,
        ← rpow_neg h1.le, ← rpow_neg h2.le] at hk
    rw [he, show d-(d-C) = C by ring,
      show x ^ (d-1) = x ^ (d-C-1) * x ^ C by rw [← rpow_add hx]; ring_nf, mul_assoc]
    exact mul_le_mul_of_nonneg_left hk (by positivity)
  · rw [show gap d C = d from min_eq_right (by linarith), sub_self, rpow_zero, one_mul]
    exact mul_le_mul_of_nonneg_left (Real.rpow_le_rpow h1.le (max_le_max ht le_rfl)
      (by linarith)) (by positivity)

theorem single_scale (hb : 0 < b) (ht : 0 < t) (he : 0 < gap d C) :
    (∫ x in (0:ℝ)..t, x ^ (d-1) * (max x b) ^ (-C)) ≤
      t ^ d * (max t b) ^ (-C) / gap d C := by
  let z := gap d C
  have hz : -1 < z-1 := by dsimp [z]; linarith
  let A := t ^ (d-z) * (max t b) ^ (-C)
  have hi : IntervalIntegrable (fun x => x ^ (z-1) * A) volume 0 t :=
    (intervalIntegral.intervalIntegrable_rpow' hz).mul_const _
  calc
    _ ≤ ∫ x in (0:ℝ)..t, x ^ (z-1) * A := by
      rw [intervalIntegral.integral_of_le ht.le, intervalIntegral.integral_of_le ht.le]
      refine integral_mono_of_nonneg ?_ hi.1 ?_
      · filter_upwards [ae_restrict_mem measurableSet_Ioc] with x hx
        have hp : 0 < x := hx.1
        change 0 ≤ x ^ (d-1) * (max x b) ^ (-C)
        positivity
      · filter_upwards [ae_restrict_mem measurableSet_Ioc] with x hx
        exact power_bound hb hx.1 hx.2 d C
    _ = _ := by
      rw [intervalIntegral.integral_mul_const, integral_rpow (Or.inl hz),
        sub_add_cancel, Real.zero_rpow he.ne', sub_zero]
      unfold A
      rw [← mul_assoc, div_mul_eq_mul_div, ← rpow_add ht, add_sub_cancel, div_mul_eq_mul_div]

end Toda.Scales
