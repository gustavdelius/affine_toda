import Vitali
import Mathlib.Analysis.MeanInequalitiesPow

open Finset MeasureTheory Real
set_option autoImplicit false
noncomputable section
namespace Toda

theorem weighted_power {I : Type} [Fintype I] (w z : I → ℝ) (hw : ∀ i, 0 ≤ w i)
    (hz : ∀ i, 0 ≤ z i) {s : ℝ} (hs : 0 < s) :
    (∑ i, w i * z i) ^ (s+1) ≤ (∑ i, w i) ^ s * ∑ i, w i * z i ^ (s+1) := by
  let W := ∑ i, w i
  have hW : 0 ≤ W := sum_nonneg fun i _ => hw i
  rcases hW.eq_or_lt with h0 | hp
  · have hzero (i) : w i = 0 := le_antisymm ((single_le_sum
        (f := w) (fun j _ => hw j) (mem_univ i)).trans h0.ge) (hw i)
    simp [hzero, Real.zero_rpow (show s+1 ≠ 0 by positivity), Real.zero_rpow hs.ne']
  have h := Real.rpow_arith_mean_le_arith_mean_rpow univ (fun i => w i / W) z
    (fun i _ => div_nonneg (hw i) hp.le) (by rw [← sum_div]; exact div_self hp.ne')
    (fun i _ => hz i) (show 1 ≤ s+1 by linarith)
  simp only [div_mul_eq_mul_div, ← sum_div] at h
  rw [Real.div_rpow (sum_nonneg fun i _ => mul_nonneg (hw i) (hz i)) hp.le,
    Real.rpow_add_one hp.ne', div_le_div_iff₀ (by positivity) hp] at h
  apply le_of_mul_le_mul_right _ hp
  convert h using 1
  dsimp [W]
  ring

namespace GasData

variable {J R : Type} [Fintype J] [Fintype R] {M N : ℕ} (g : GasData J R M)

def coeff (j : Fin N → J) := (∏ i, g.activity (j i)) / N.factorial

def moment (p : ℝ) (C : Pairs N M) := ∑ j, g.coeff j * g.weightAt j C ^ p

theorem moment_one (C : Pairs N M) : g.moment 1 C = g.density C := by
  simp only [moment, coeff, Real.rpow_one, div_mul_eq_mul_div, ← sum_div, density]

theorem moment_le {s : ℝ} (hs : 0 < s) (C : Pairs N M) :
    ‖g.density C‖ ^ (s+1) ≤
      (∑ j : Fin N → J, g.coeff j) ^ s * g.moment (s+1) C := by
  rw [Real.norm_eq_abs, abs_of_nonneg (g.density_nn C), ← g.moment_one C]
  simp only [moment, Real.rpow_one]
  apply weighted_power _ _ _ _ hs
  · exact fun j => div_nonneg (prod_nonneg (fun _ _ => g.nonneg _)) (by positivity)
  · exact fun j => (exp_pos _).le

end GasData

/-- At N=0 the external interaction need not be at most one. -/
theorem external_only {q2 c p : ℝ} (hq : 0 < q2) (hc : 0 < c) (hp : 0 < p)
    (C κ : ℝ) :
    C ^ (0 : ℕ) * ((Nat.factorial 0 : ℕ) : ℝ) ^ (p * κ) < Real.exp (p * q2 * c) := by
  simpa using (Real.one_lt_exp_iff.mpr (mul_pos (mul_pos hp hq) hc))

end Toda
