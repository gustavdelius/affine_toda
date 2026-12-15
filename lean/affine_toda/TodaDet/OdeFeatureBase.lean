module

public import TodaResolvent.PaisKernel
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.MeasureTheory.Function.L2Space

/-! One-sided exponential features in Lebesgue L².
The overlap of two features is an integral up to the earlier endpoint. -/
@[expose] public section
noncomputable section
namespace Toda.Feature
open Complex Set Filter MeasureTheory
open scoped ComplexConjugate

variable {k w : ℂ}

def F (k : ℂ) (x : ℝ) : ℝ → ℂ :=
  (Iic x).indicator (fun t : ℝ => exp (-k * ↑(x-t)))

theorem mem (hk : 0 < k.re) (x : ℝ) : MemLp (F k x) 2 volume := by
  apply (memLp_indicator_iff_restrict measurableSet_Iic.nullMeasurableSet).mpr
  have c : Continuous (fun t : ℝ => exp (-k * ↑(x-t))) := by fun_prop
  apply (memLp_two_iff_integrable_sq_norm c.aestronglyMeasurable).mpr
  have h : Integrable (fun t : ℝ => Real.exp (2*k.re*t)) (volume.restrict (Iic x)) :=
    integrableOn_exp_mul_Iic (by positivity) x
  apply (h.const_mul (Real.exp (-2*k.re*x))).congr
  filter_upwards with t
  rw [norm_exp,mul_re,neg_re,ofReal_re,ofReal_im,mul_zero,sub_zero,sq,
    ← Real.exp_add,← Real.exp_add]
  congr 1
  ring

def vec (k : ℂ) (hk : 0 < k.re) (x : ℝ) : Lp ℂ 2 (volume : Measure ℝ) :=
  (mem hk x).toLp _

theorem pair (k w : ℂ) (x y t : ℝ) :
    inner ℂ (F k x t) (F w y t) =
      (Iic (min x y)).indicator
        (fun t : ℝ => exp (-conj k * x - w * y) * exp ((conj k + w)*t)) t := by
  rw [RCLike.inner_apply',F,F]
  by_cases a : t ≤ x
  · by_cases b : t ≤ y
    · rw [indicator_of_mem (mem_Iic.mpr a),indicator_of_mem (mem_Iic.mpr b),
        indicator_of_mem (mem_Iic.mpr (le_min a b)),← exp_conj,map_mul,map_neg,
        conj_ofReal,ofReal_sub,ofReal_sub,← exp_add,← exp_add]
      congr 1
      ring
    · simp [indicator,le_min_iff,b]
  · simp [indicator,le_min_iff,a]

theorem pairing (hk : 0 < k.re) (hw : 0 < w.re) (x y : ℝ) :
    inner ℂ (vec k hk x) (vec w hw y) =
      exp (-conj k * x - w * y + (conj k + w) * ↑(min x y)) / (conj k + w) := by
  have p : 0 < (conj k + w).re := by rw [add_re,conj_re]; exact add_pos hk hw
  rw [L2.inner_def]
  trans ∫ t, inner ℂ (F k x t) (F w y t)
  · apply integral_congr_ae
    filter_upwards [(mem hk x).coeFn_toLp,(mem hw y).coeFn_toLp] with t a b
    exact congrArg₂ (inner ℂ) a b
  · simp_rw [pair]
    rw [integral_indicator measurableSet_Iic,integral_const_mul,integral_exp_mul_complex_Iic p,
      ← mul_div_assoc,← exp_add]

end Toda.Feature
