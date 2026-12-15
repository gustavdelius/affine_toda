module

public import TodaDet.SplitFeature
public import Mathlib.MeasureTheory.Integral.Pi

/-! The linear term of the Fredholm series, with a quadratic remainder
uniform in the measure and in the kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open MeasureTheory Toda.Fredholm

theorem term_zero {ι : Type*} [MeasurableSpace ι] (μ : Measure ι) (K : ι → ι → ℂ) :
    term μ K 0 = 1 := by
  simp [term, integrand, product, measureReal_def, Matrix.det_fin_zero]

theorem term_one {ι : Type*} [MeasurableSpace ι] (μ : Measure ι) [IsFiniteMeasure μ]
    (K : ι → ι → ℂ) : term μ K 1 = ∫ i, K i i ∂μ := by
  simpa [term, integrand, sample, product, Matrix.det_fin_one] using
    integral_fintype_prod_eq_pow (ι := Fin 1) (μ := μ) (fun x => K x x)

theorem first_bound :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ (ι : Type*) [MeasurableSpace ι] (μ : Measure ι) [IsFiniteMeasure μ]
      (K : ι → ι → ℂ), (∀ i j, ‖K i j‖ ≤ 1) → μ.real Set.univ ≤ 1 →
        ‖Fredholm.det μ K - 1 - ∫ i, K i i ∂μ‖ ≤ C * (μ.real Set.univ)^2 := by
  let f := fun k : ℕ => (Real.sqrt k)^k * (1 : ℝ)^k / k.factorial
  have s : Summable (fun n => f (n + 2)) :=
    (summable_nat_add_iff 2).mpr (Pais.majorant zero_le_one)
  refine ⟨∑' n, f (n + 2), tsum_nonneg (fun n => by unfold f; positivity), ?_⟩
  intro ι _ μ _ K b m
  have b' (n : ℕ) : ‖term μ K (n + 2)‖ ≤ f (n + 2) * (μ.real Set.univ)^2 := by
    refine (SplitDet.term_bound zero_le_one b (n + 2)).trans ?_
    unfold f
    rw [one_mul, one_pow, mul_one, div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
      (pow_le_pow_of_le_one measureReal_nonneg m (by omega)) (by positivity)) (by positivity)
  have h := s.mul_right ((μ.real Set.univ)^2)
  have a : Summable (fun n : ℕ => ‖term μ K (n + 2)‖) :=
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) b' h
  have r : Fredholm.det μ K - 1 - (∫ i, K i i ∂μ) = ∑' n, term μ K (n + 2) := by
    rw [Fredholm.det, ← a.of_norm.sum_add_tsum_nat_add' (f := term μ K) (k := 2),
      Finset.sum_range_succ, Finset.sum_range_one, term_zero, term_one]
    ring
  rw [r, ← s.tsum_mul_right]
  exact (norm_tsum_le_tsum_norm a).trans (a.tsum_le_tsum b' h)

end Toda.Fred
