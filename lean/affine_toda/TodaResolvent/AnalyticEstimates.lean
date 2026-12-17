module

public import TodaAnalysis.HalfLines
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.Analysis.Complex.CauchyIntegral

/-! Uniform quadratic bounds for exponentials on either half-line. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Complex MeasureTheory Filter Topology Toda.Domain

def majorant (r x : ℝ) := Real.exp (-(r * |x|))

theorem integrable {r : ℝ} (hr : 0 < r) : MemLp (majorant r) 2 volume := by
  have c : Continuous (majorant r) := by unfold majorant; fun_prop
  suffices MemLp (majorant r) 2 leftMeasure ∧ MemLp (majorant r) 2 rightMeasure by
    have h := this.1.add_measure this.2
    rwa [leftMeasure, rightMeasure, ← Set.compl_Iic, Measure.restrict_add_restrict_compl measurableSet_Iic] at h
  constructor
  · apply (memLp_two_iff_integrable_sq_norm c.aestronglyMeasurable).mpr
    refine (integrableOn_exp_mul_Iic (add_pos hr hr) 0).congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx
    simp only [majorant, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _), abs_of_nonpos hx,
      mul_neg, neg_neg, sq, ← Real.exp_add, add_mul]
  · apply (memLp_two_iff_integrable_sq_norm c.aestronglyMeasurable).mpr
    refine (integrableOn_exp_mul_Ioi (neg_lt_zero.mpr (add_pos hr hr)) 0).congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    simp only [majorant, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _),
      abs_of_pos (show 0 < x from hx), sq, ← Real.exp_add, neg_mul, add_mul, neg_add_rev]

theorem absorb {r : ℝ} (hr : 0 < r) (x : ℝ) :
    |x| ^ 2 ≤ 2 / r^2 * Real.exp (r * |x|) := by
  have a := Real.pow_div_factorial_le_exp (r*|x|) (show 0 ≤ r * |x| by positivity) 2
  norm_num [Nat.factorial, mul_pow] at a
  rw [div_mul_eq_mul_div, le_div_iff₀ (sq_pos_of_pos hr), sq_abs]
  nlinarith

theorem modulate (z : ℂ) (x : ℝ) : ‖exp (z*x)‖ = Real.exp (z.re*x) := by
  simp [norm_exp]

theorem remainder {z u : ℂ} {r x : ℝ} (hr : 0 < r)
    (hz : z.re*x ≤ -(3*r*|x|)) (hu : ‖u‖ ≤ r) (b : ℂ) :
    ‖exp ((z+u)*x) * b - exp (z*x) * b - u * (exp (z*x) * x * b)‖ ≤
      ‖b‖ * (2/r^2) * ‖u‖^2 * majorant r x := by
  have h := norm_exp_sub_sum_le_norm_mul_exp (u*x) 2
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, one_mul, pow_zero, pow_one,
    Nat.factorial_zero, Nat.factorial_one, Nat.cast_one, div_one, norm_mul, norm_real,
    Real.norm_eq_abs, mul_pow] at h
  rw [show exp ((z+u)*x)*b - exp (z*x)*b - u*(exp (z*x)*x*b) =
    exp (z*x)*b*(exp (u*x) - (1+u*x)) by rw [add_mul,exp_add]; ring,
    norm_mul, norm_mul, modulate]
  have le : Real.exp (z.re*x) * Real.exp (r*|x|) * Real.exp (‖u‖*|x|) ≤ majorant r x := by
    rw [← Real.exp_add, ← Real.exp_add, majorant, Real.exp_le_exp]
    linarith [mul_le_mul_of_nonneg_right hu (abs_nonneg x)]
  refine (mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ Real.exp (z.re*x)*‖b‖)).trans ?_
  calc
    _ ≤ Real.exp (z.re*x)*‖b‖*(‖u‖^2*(2/r^2*Real.exp (r*|x|))*Real.exp (‖u‖*|x|)) := by
      gcongr
      exact absorb hr x
    _ = ‖b‖ * (2/r^2) * ‖u‖^2 *
        (Real.exp (z.re*x) * Real.exp (r*|x|) * Real.exp (‖u‖*|x|)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left le (by positivity)

end Toda.HalfPlane
