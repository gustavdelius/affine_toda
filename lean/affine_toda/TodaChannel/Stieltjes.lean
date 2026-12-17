module

public import TodaChannel.StieltjesLog

/-! The Stieltjes transform of the complex Poisson kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex MeasureTheory Set

theorem stieltjes {b s : ℂ} (hb : 0 < b.re) (hs : 0 < s.re) (hn : s^2 ≠ b^2) :
    (∫ k : ℝ in Ioi 0, (2*b/(Real.pi*((k:ℂ)^2+b^2))) * ((k:ℂ)^2+s^2)⁻¹) =
      (s*(s+b))⁻¹ := by
  have i := sub_ne_zero.mpr hn
  trans ∫ k : ℝ in Ioi 0, (2*b/(Real.pi*(s^2-b^2))) *
    (((k:ℂ)^2+b^2)⁻¹ - ((k:ℂ)^2+s^2)⁻¹)
  · refine setIntegral_congr_fun measurableSet_Ioi fun k _ => ?_
    have p := poisson_ne hb k
    have q := poisson_ne hs k
    rw [inv_sub_inv p q,add_sub_add_left_eq_sub,div_mul_eq_div_div (2*b) _ (s^2-b^2),
      div_mul_div_cancel₀ i]
    simp only [div_eq_mul_inv,mul_inv_rev]
    ring
  rw [integral_const_mul,integral_sub (poisson_raw_int hb) (poisson_raw_int hs),
    poisson_raw hb,poisson_raw hs]
  have v := ofReal_ne_zero.mpr Real.pi_ne_zero
  have x : b ≠ 0 := slitPlane_ne_zero (Or.inl hb)
  have y : s ≠ 0 := slitPlane_ne_zero (Or.inl hs)
  have z : s+b ≠ 0 := slitPlane_ne_zero (Or.inl (by rw [add_re]; exact add_pos hs hb))
  rw [div_sub_div _ _ (mul_ne_zero two_ne_zero x) (mul_ne_zero two_ne_zero y)]
  field_simp
  ring

end Toda.Channel
