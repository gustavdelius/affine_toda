module

public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.Analysis.SpecialFunctions.Complex.LogDeriv
public import Mathlib.Analysis.Complex.RealDeriv

/-! The two factors of the complex Poisson denominator have real part
`b.re`. In particular they avoid the logarithm's branch cut. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex MeasureTheory Set Filter Topology

variable {b : ℂ}

theorem poisson_factor (b : ℂ) (k : ℝ) :
    (k:ℂ)^2+b^2 = (b+k*I)*(b-k*I) := by
  rw [← sq_sub_sq,mul_pow,I_sq]
  ring

theorem poisson_lower (hb : 0 < b.re) (k : ℝ) :
    b.re^2 ≤ ‖(k:ℂ)^2+b^2‖ := by
  rw [poisson_factor,norm_mul,sq]
  exact mul_le_mul (by simpa using re_le_norm (b+k*I))
    (by simpa using re_le_norm (b-k*I)) hb.le (norm_nonneg _)

theorem poisson_ne (hb : 0 < b.re) (k : ℝ) :
    (k:ℂ)^2+b^2 ≠ 0 :=
  norm_pos_iff.mp ((pow_pos hb 2).trans_le (poisson_lower hb k))

theorem poisson_raw_int (hb : 0 < b.re) :
    IntegrableOn (fun k : ℝ => ((k:ℂ)^2+b^2)⁻¹) (Ioi 0) := by
  have c : Continuous (fun k : ℝ => ((k:ℂ)^2+b^2)⁻¹) :=
    Continuous.inv₀ (by fun_prop) (poisson_ne hb)
  apply Integrable.integrableOn
  refine (integrable_inv_one_add_sq.const_mul (1 + ‖1-b^2‖ / b.re^2)).mono'
    c.aestronglyMeasurable (Eventually.of_forall fun k => ?_)
  rw [norm_inv,← div_eq_mul_inv,le_div_iff₀ (by positivity),mul_comm,← div_eq_mul_inv,
    div_le_iff₀ (norm_pos_iff.mpr (poisson_ne hb k)),add_mul,one_mul]
  calc
    1+k^2 = ‖((k:ℂ)^2+b^2)+(1-b^2)‖ := by
      rw [show ((k:ℂ)^2+b^2)+(1-b^2) = ↑(1+k^2 : ℝ) by push_cast; ring,
        norm_real,Real.norm_eq_abs,abs_of_pos (by positivity)]
    _ ≤ _ := (norm_add_le _ _).trans <| add_le_add le_rfl <| by
      rw [div_mul_eq_mul_div,le_div_iff₀ (by positivity)]
      exact mul_le_mul_of_nonneg_left (poisson_lower hb k) (norm_nonneg _)

theorem poisson_int (hb : 0 < b.re) :
    IntegrableOn (fun k : ℝ => 2*b/(Real.pi*((k:ℂ)^2+b^2))) (Ioi 0) := by
  simp_rw [div_mul_eq_div_div,div_eq_mul_inv]
  exact (poisson_raw_int hb).const_mul _

end Toda.Channel
