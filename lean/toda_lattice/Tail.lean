import Orders
import Mathlib.Analysis.SpecialFunctions.Pow.Integral
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

open MeasureTheory Set
open scoped ENNReal
noncomputable section
set_option autoImplicit false
namespace Toda.NN

variable {X : Type} [MeasurableSpace X] {μ : Measure X} [IsFiniteMeasure μ]

/-- A weak-L¹ tail gives a uniform fractional moment. -/
theorem fractional (μ : Measure X) [IsFiniteMeasure μ] {γ : ℝ} (hg : 0 ≤ γ) (hu : γ < 1)
    (K : ℝ≥0∞) (hk : K ≠ ⊤) :
    ∃ C : ℝ, ∀ f : X → ℝ≥0∞, Measurable f → (∀ᵐ x ∂μ, f x ≠ ⊤) →
    (∀ t : ℝ, 1 < t → μ {x | ENNReal.ofReal t < f x} ≤ K * ENNReal.ofReal (t⁻¹)) →
    (∫⁻ x, f x ^ γ ∂μ) ≤ ENNReal.ofReal C := by
  rcases hg.eq_or_lt with h | h
  · subst γ
    exact ⟨(μ Set.univ).toReal, fun _ _ _ _ => by simp [ENNReal.ofReal_toReal]⟩
  let P := ∫⁻ t : ℝ in Ioc 0 1, ENNReal.ofReal (t ^ (γ - 1))
  let Q := ∫⁻ t : ℝ in Ioi 1, ENNReal.ofReal (t ^ (γ - 2))
  have hp : P < ⊤ := by
    have hi : IntervalIntegrable (fun t : ℝ => t ^ (γ-1)) volume 0 1 :=
      intervalIntegral.intervalIntegrable_rpow' (by linarith)
    apply (hasFiniteIntegral_iff_ofReal _).mp hi.1.hasFiniteIntegral
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht
    exact Real.rpow_nonneg ht.1.le _
  have hq : Q < ⊤ := by
    have hi := integrableOn_Ioi_rpow_of_lt (a := γ-2) (by linarith) zero_lt_one
    apply (hasFiniteIntegral_iff_ofReal _).mp hi.hasFiniteIntegral
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    exact Real.rpow_nonneg (le_trans zero_le_one (mem_Ioi.mp ht).le) _
  let B := ENNReal.ofReal γ * (μ Set.univ * P + K * Q)
  have hb : B ≠ ⊤ := ENNReal.mul_ne_top ENNReal.ofReal_ne_top (ENNReal.add_ne_top.mpr
    ⟨ENNReal.mul_ne_top (measure_ne_top _ _) hp.ne, ENNReal.mul_ne_top hk hq.ne⟩)
  refine ⟨B.toReal, ?_⟩
  intro f hm hf tail
  rw [ENNReal.ofReal_toReal hb]
  have he : (∫⁻ x, f x ^ γ ∂μ) = ∫⁻ x, ENNReal.ofReal ((f x).toReal ^ γ) ∂μ := by
    apply lintegral_congr_ae
    filter_upwards [hf] with x hx
    rw [← ENNReal.ofReal_rpow_of_nonneg ENNReal.toReal_nonneg hg, ENNReal.ofReal_toReal hx]
  rw [he, lintegral_rpow_eq_lintegral_meas_lt_mul μ
    (Filter.Eventually.of_forall fun _ => ENNReal.toReal_nonneg) hm.ennreal_toReal.aemeasurable h]
  apply mul_le_mul_right
  rw [show Ioi (0:ℝ) = Ioc 0 1 ∪ Ioi 1 by ext t; simp]
  refine (lintegral_union_le _ _ _).trans (add_le_add ?_ ?_)
  · unfold P
    rw [← lintegral_const_mul' _ _ (measure_ne_top _ _)]
    exact lintegral_mono fun _ => mul_le_mul_left (measure_mono (subset_univ _)) _
  · unfold Q
    rw [← lintegral_const_mul' _ _ hk]
    apply lintegral_mono_ae
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    have ht1 := mem_Ioi.mp ht
    have ht0 : 0 < t := by linarith
    have hsub : {x | t < (f x).toReal} ⊆ {x | ENNReal.ofReal t < f x} := by
      intro x hx
      change t < (f x).toReal at hx
      by_cases he : f x = ⊤
      · simp [he] at hx; linarith
      exact (ENNReal.ofReal_lt_iff_lt_toReal ht0.le he).mpr hx
    refine (mul_le_mul_left ((measure_mono hsub).trans (tail t ht1)) _).trans (le_of_eq ?_)
    rw [mul_assoc, ← ENNReal.ofReal_mul (inv_nonneg.mpr ht0.le),
      show γ - 2 = -1 + (γ - 1) by ring, Real.rpow_add ht0, Real.rpow_neg_one]

end Toda.NN
