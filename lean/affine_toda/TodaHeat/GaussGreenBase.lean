module

public import TodaSheet.Green
public import TodaSheet.ModeProjection

/-! The free Green kernel is square integrable in either argument.
For ordered endpoints integrate the product over the three intervals. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter MeasureTheory Set Complex
variable {k : ℂ} {x y : ℝ}

theorem green_symm (k : ℂ) (x y : ℝ) : Pais.green k x y = Pais.green k y x := by
  rw [Pais.green,Pais.green,abs_sub_comm]

theorem green_mem (hk : 0 < k.re) (x : ℝ) : MemLp (Pais.green k x) 2 volume := by
  apply (((Feature.mem hk x).add (Kernel11.reflected hk x)).const_mul (2*k)⁻¹).ae_eq
  filter_upwards [show ∀ᵐ t : ℝ, t ≠ x from ae_iff.mpr (by simp)] with t h
  exact (Kernel11.sum_kernel k x t h).symm

theorem green_integrable (hk : 0 < k.re) (x y : ℝ) :
    Integrable (fun t => Pais.green k x t * Pais.green k t y) := by
  simp_rw [fun t => green_symm k t y]
  exact (green_mem hk x).integrable_mul (green_mem hk y)

theorem left_tail (hk : 0 < k.re) (h : x ≤ y) :
    (∫ t in Iic x, Pais.green k x t * Pais.green k t y) =
      exp (-k * ↑(y-x)) / (2*k) / (2*k)^2 := by
  have a : 0 < (2*k).re := by rw [two_mul,add_re]; exact add_pos hk hk
  trans ∫ t in Iic x, exp (-k * ((x : ℂ)+y)) * exp (2*k*t) / (2*k)^2
  · refine setIntegral_congr_fun measurableSet_Iic fun t ht => ?_
    have e : t ≤ x := ht
    rw [Pais.green,Pais.green,abs_of_nonneg (sub_nonneg.mpr e),
      abs_of_nonpos (sub_nonpos.mpr (e.trans h)),div_mul_div_comm,← exp_add,← exp_add,
      ofReal_neg,ofReal_sub,ofReal_sub]
    ring_nf
  · rw [integral_div,integral_const_mul,integral_exp_mul_complex_Iic a,
      ← mul_div_assoc,← exp_add,ofReal_sub]
    ring_nf

theorem right_tail (hk : 0 < k.re) (h : x ≤ y) :
    (∫ t in Ioi y, Pais.green k x t * Pais.green k t y) =
      exp (-k * ↑(y-x)) / (2*k) / (2*k)^2 := by
  have a : (-(2*k)).re < 0 := by
    rw [neg_re,two_mul,add_re]
    exact neg_neg_of_pos (add_pos hk hk)
  trans ∫ t in Ioi y, exp (k * ((x : ℂ)+y)) * exp (-(2*k)*t) / (2*k)^2
  · refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
    have e : y ≤ t := (mem_Ioi.mp ht).le
    rw [Pais.green,Pais.green,abs_of_nonpos (sub_nonpos.mpr (h.trans e)),
      abs_of_nonneg (sub_nonneg.mpr e),div_mul_div_comm,← exp_add,← exp_add,
      ofReal_neg,ofReal_sub,ofReal_sub]
    ring_nf
  · rw [integral_div,integral_const_mul,integral_exp_mul_complex_Ioi a,
      neg_div_neg_eq,← mul_div_assoc,← exp_add,ofReal_sub]
    ring_nf

theorem between (k : ℂ) (h : x ≤ y) :
    (∫ t in x..y, Pais.green k x t * Pais.green k t y) =
      ↑(y-x) * (exp (-k * ↑(y-x)) / (2*k)^2) := by
  rw [intervalIntegral.integral_of_le h]
  trans ∫ _ in Ioc x y, exp (-k * ↑(y-x)) / (2*k)^2
  · refine setIntegral_congr_fun measurableSet_Ioc fun t ht => ?_
    rw [Pais.green,Pais.green,abs_of_nonpos (sub_nonpos.mpr ht.1.le),
      abs_of_nonpos (sub_nonpos.mpr ht.2),div_mul_div_comm,← exp_add]
    simp only [ofReal_neg,ofReal_sub]
    ring_nf
  · rw [setIntegral_const,Real.volume_real_Ioc_of_le h,real_smul]

end Toda.Gauss
