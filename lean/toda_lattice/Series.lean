import MilestoneII
import Mathlib.Analysis.Normed.Group.Tannery
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

open Filter Topology MeasureTheory Real
set_option autoImplicit false
noncomputable section
namespace Toda

def envelope (M : ℕ) (B s : ℝ) (n : ℕ) : ℝ :=
  B ^ n * ((n+M).factorial : ℝ) ^ s / n.factorial

/-- The factorial shift counts external charges. -/
theorem summable_envelope (M : ℕ) {B s : ℝ} (hB : 0 ≤ B) (hs : 0 ≤ s) (hu : s < 1) :
    Summable (envelope M B s) := by
  have ht : Tendsto (fun n : ℕ => ((n : ℝ) + 1) ^ (1-s)) atTop atTop :=
    (tendsto_rpow_atTop (sub_pos.mpr hu)).comp (tendsto_atTop_mono
      (f := fun n : ℕ => (n : ℝ)) (g := fun n : ℕ => (n : ℝ) + 1)
      (fun n => le_add_of_nonneg_right zero_le_one) tendsto_natCast_atTop_atTop)
  refine summable_of_ratio_norm_eventually_le (r := (1/2 : ℝ)) (by norm_num) ?_
  filter_upwards [ht.eventually (eventually_ge_atTop (2 * B * ((M:ℝ)+1)^s))] with n hn
  rw [rpow_sub (by positivity), rpow_one, le_div_iff₀ (by positivity)] at hn
  have hr : B * ((n:ℝ) + M + 1) ^ s / (n+1) ≤ 1/2 := by
    rw [div_le_iff₀ (by positivity)]
    have hh := rpow_le_rpow (by positivity : 0 ≤ (n:ℝ) + M + 1)
      (show (n:ℝ) + M + 1 ≤ ((M:ℝ)+1)*(n+1) by nlinarith) hs
    rw [mul_rpow (by positivity) (by positivity)] at hh
    linarith [mul_le_mul_of_nonneg_left hh hB]
  have hp (j : ℕ) : 0 ≤ envelope M B s j := by unfold envelope; positivity
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (hp _), abs_of_nonneg (hp _)]
  refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_right hr (hp n))
  unfold envelope
  rw [show n + 1 + M = n + M + 1 by omega, Nat.factorial_succ, Nat.factorial_succ,
    Nat.cast_mul, Nat.cast_mul, Nat.cast_add, Nat.cast_add, Nat.cast_add,
    Nat.cast_one, mul_rpow (by positivity) (by positivity), pow_succ]
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem series_limit {f : ℕ → ℕ → ℝ} {g b : ℕ → ℝ}
    (hb : Summable b) (h : ∀ n, Tendsto (fun k => f k n) atTop (𝓝 (g n)))
    (hd : ∀ k n, ‖f k n‖ ≤ b n) :
    (∀ k, Summable (f k)) ∧ Summable g ∧
    Tendsto (fun k => ∑' n, f k n) atTop (𝓝 (∑' n, g n)) := by
  refine ⟨fun k => .of_norm_bounded hb (hd k), .of_norm_bounded hb ?_,
    tendsto_tsum_of_dominated_convergence hb h (Eventually.of_forall hd)⟩
  intro n
  exact le_of_tendsto (h n).norm (Eventually.of_forall (fun k => hd k n))

end Toda
