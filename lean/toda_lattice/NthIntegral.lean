import GainScale

open Real Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN
variable {X : Type} [MetricSpace X] [MeasurableSpace X] [Nonempty X]
    {μ : Measure X} [IsFiniteMeasure μ] {d : X → X → ℝ} {D γ : ℝ} {m : ℕ}

theorem nth_integral (h : Planar μ d) (hD : 0 < D) (hm : 0 < m)
    (hg : 0 ≤ γ) (hu : γ < 2*m/(m+1)) :
    ∃ C : ℝ≥0∞, C ≠ ⊤ ∧ ∀ (N : ℕ) (r : (Fin N → X) → Fin N → ℝ),
    (∀ᵐ x ∂Measure.pi (fun _ : Fin N => μ), ∀ i, Enough D m d x i (r x i)) →
    (∫⁻ x, ∏ i, ENNReal.ofReal ((D/r x i)^γ) ∂Measure.pi (fun _ => μ)) ≤
      C ^ N * (N.factorial:ℝ≥0∞)^(γ/2) := by
  obtain ⟨C,hc,he⟩ := gain_integral h hD hm hg hu
  have hh : growth γ ≠ ⊤ := ENNReal.rpow_ne_top_of_nonneg (by positivity) ENNReal.ofReal_ne_top
  have hk : capCost D γ ≠ ⊤ := ENNReal.ofReal_ne_top
  refine ⟨capCost D γ * growth γ ^ 2 * C,
    ENNReal.mul_ne_top (ENNReal.mul_ne_top hk (ENNReal.pow_ne_top hh)) hc,?_⟩
  intro N r hr
  let B := capCost D γ ^ N * (((↑(N+1:ℕ) : ℝ≥0∞)^N)^(γ/2))
  have hf : B ≠ ⊤ := ENNReal.mul_ne_top (ENNReal.pow_ne_top hk)
    (ENNReal.rpow_ne_top_of_nonneg (by positivity) (ENNReal.pow_ne_top (by simp)))
  calc
    _ ≤ ∫⁻ x, B * ENNReal.ofReal (exp (γ/2 * ∑ i, gain D (N+1) (r x i)))
        ∂Measure.pi (fun _ => μ) := by
      apply lintegral_mono_ae
      filter_upwards [hr] with x hx
      exact scale_gain hD hg (r x) (fun i => (hx i).1)
    _ ≤ _ := by
      rw [lintegral_const_mul' _ _ hf]
      refine (mul_le_mul' (mul_le_mul_right (factorial_growth hg N) (capCost D γ ^ N))
        (he N r hr)).trans_eq ?_
      rw [mul_pow,mul_pow]
      ac_rfl

end Toda.NN
