module

public import Mathlib.MeasureTheory.Integral.Bochner.SumMeasure
public import Mathlib.Analysis.Complex.Basic

/-! A countable summable weight gives a finite measure integrating bounded functions by summation. -/
@[expose] public section
noncomputable section
namespace Toda.NuclearDet
open Filter Topology MeasureTheory Complex
open scoped ComplexConjugate
variable {α ι : Type*} {p q : ι → α → ℂ} {K : α → α → ℂ} {B : ℝ}

theorem atomic {ι : Type} [Countable ι] [MeasurableSpace ι] [MeasurableSingletonClass ι]
    {w : ι → ℝ} (p : ∀ i, 0 ≤ w i) (s : Summable w) :
    ∃ μ : Measure ι, IsFiniteMeasure μ ∧ ∀ f : ι → ℂ, (∃ C : ℝ, ∀ i, ‖f i‖ ≤ C) →
      HasSum (fun i => (w i : ℂ) * f i) (∫ i, f i ∂μ) := by
  refine ⟨Measure.sum (fun i => ENNReal.ofReal (w i) • Measure.dirac i),⟨?_⟩,?_⟩
  · rw [Measure.sum_apply _ MeasurableSet.univ]
    simpa using s.tsum_ofReal_lt_top
  rintro f ⟨C,hC⟩
  have b : Summable (fun i => (ENNReal.ofReal (w i)).toReal * ‖f i‖) := by
    simp_rw [fun i => ENNReal.toReal_ofReal (p i)]
    exact Summable.of_nonneg_of_le (fun i => mul_nonneg (p i) (norm_nonneg _))
      (fun i => mul_le_mul_of_nonneg_left (hC i) (p i)) (s.mul_right C)
  have r := hasSum_integral_sum_dirac (f := f) (x := fun i => i)
    (c := fun i => ENNReal.ofReal (w i)) (fun _ => ENNReal.ofReal_ne_top) b
  simp_rw [fun i => ENNReal.toReal_ofReal (p i),real_smul] at r
  exact r

end Toda.NuclearDet
