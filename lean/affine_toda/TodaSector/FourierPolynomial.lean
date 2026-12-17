module

public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral

/-! The exponential heat weight absorbs a quadratic resolvent
growth factor on either horizontal ray of the half-strip. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Set MeasureTheory

theorem affine_majorant (z : ℂ) (M : ℝ) {x : ℝ} (hx : 1 ≤ x) :
    ‖1 + ‖(x:ℂ) + z‖ * M‖ ≤ x * (1 + (1+‖z‖)*‖M‖) := by
  have p : ‖(x:ℂ) + z‖ ≤ x * (1 + ‖z‖) := by
    refine (norm_add_le _ _).trans ?_
    rw [Complex.norm_real,Real.norm_of_nonneg (zero_le_one.trans hx),mul_add,mul_one]
    exact add_le_add le_rfl (le_mul_of_one_le_left (norm_nonneg z) hx)
  refine (norm_add_le _ _).trans ?_
  rw [norm_one,norm_mul,norm_norm,mul_add x 1,mul_one,← mul_assoc]
  exact add_le_add hx (mul_le_mul_of_nonneg_right p (norm_nonneg M))

theorem polynomial_int (w : ℂ) (a y M N : ℝ) {t : ℝ} (ht : 0 < t) :
    IntegrableOn (fun x : ℝ => Real.exp (-t*x) *
      ((1 + ‖((x:ℂ)+y*Complex.I)-w‖ * M)^2 * N)) (Ioi a) := by
  let f := fun x : ℝ => Real.exp (-t*x) * ((1 + ‖((x:ℂ)+y*Complex.I)-w‖ * M)^2 * N)
  have c : Continuous f := by unfold f; fun_prop
  have k : IntegrableOn (fun x : ℝ => x^2 * Real.exp (-t*x)) (Ioi 0) := by
    simpa only [Real.rpow_two,Real.rpow_one] using
      integrableOn_rpow_mul_exp_neg_mul_rpow (by norm_num : (-1:ℝ) < 2) zero_lt_one ht
  let z := (y:ℂ)*Complex.I-w
  let C := 1 + (1+‖z‖)*‖M‖
  have b : IntegrableOn f (Ioi 1) := by
    refine ((k.mono_set (Ioi_subset_Ioi zero_le_one)).mul_const (C^2 * ‖N‖)).mono'
      c.aestronglyMeasurable ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    have p : 1 ≤ x := (mem_Ioi.mp hx).le
    unfold f
    rw [add_sub_assoc,norm_mul,norm_mul,norm_pow,Real.norm_of_nonneg (Real.exp_pos _).le]
    refine le_trans (mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) (affine_majorant z M p) 2)
        (norm_nonneg N)) (Real.exp_pos _).le) ?_
    change Real.exp (-t*x) * ((x*C)^2 * ‖N‖) ≤ x^2 * Real.exp (-t*x) * (C^2 * ‖N‖)
    exact le_of_eq (by ring)
  have d : IntegrableOn f (Icc a 1) := c.integrableOn_Icc
  refine (d.union b).mono_set ?_
  intro x hx
  rcases le_or_gt x 1 with p|p
  · exact Or.inl ⟨(mem_Ioi.mp hx).le,p⟩
  · exact Or.inr p

end Toda.Sector
