import CylinderIntegral

open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {T : ℝ} [Fact (0 < T)] {M N : ℕ}

theorem meas_inf {Y I : Type} [MeasurableSpace Y] (s : Finset I) {f : I → Y → ℝ≥0∞}
    (hf : ∀ i, Measurable (f i)) : Measurable (fun x => s.inf (fun i => f i x)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    simp only [Finset.inf_insert]
    exact (hf i).inf ih

def integrand (r γ : ℝ) (v : Fin M → Point T) (x : Fin N → Point T) :=
  (∏ i, movingDist r x v i ^ (-γ)) * (∏ j, fixedDist r x v j ^ (-γ))

omit [Fact (0 < T)] in
theorem measurable_integrand (r γ : ℝ) (v : Fin M → Point T) :
    Measurable (integrand (N := N) r γ v) := by
  unfold integrand
  apply Measurable.mul
  · apply Finset.measurable_prod
    intro i _
    apply Measurable.pow _ measurable_const
    unfold movingDist
    apply Measurable.inf
    · apply Measurable.inf measurable_const
      apply meas_inf
      intro j
      unfold distance
      fun_prop
    · apply meas_inf
      intro j
      unfold distance
      fun_prop
  · apply Finset.measurable_prod
    intro j _
    apply Measurable.pow _ measurable_const
    unfold fixedDist
    apply Measurable.inf measurable_const
    apply meas_inf
    intro i
    unfold distance
    fun_prop

/-- Real-valued version. The exceptional set where the extended product
is infinite has measure zero. -/
theorem integral_bound (T L : ℝ) [Fact (0 < T)] (hL : 0 < L)
    {γ : ℝ} (hg : 0 ≤ γ) (hu : γ < 1) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ (M : ℕ) (v : Fin M → Point T), Function.Injective v →
      ∃ c : ℝ, 0 ≤ c ∧ ∀ N : ℕ,
        let μ := Measure.pi (fun _ : Fin N => cylinder T L)
        let F := integrand (N := N) (min T L / 4) γ v
        (∀ᵐ x ∂μ, F x < ⊤) ∧ Integrable (fun x => (F x).toReal) μ ∧
        (∫ x, (F x).toReal ∂μ) ≤ c * C ^ N * (↑(N+M).factorial : ℝ) ^ (γ/2) := by
  obtain ⟨C,hC,h⟩ := nearest_neighbour_integral T L hL hg hu
  refine ⟨C.toReal, ENNReal.toReal_nonneg, ?_⟩
  intro M v hv
  obtain ⟨c,hc,hh⟩ := h M v hv
  refine ⟨c.toReal, ENNReal.toReal_nonneg, ?_⟩
  intro N μ F
  have hmeas : AEMeasurable F μ := (measurable_integrand _ _ _).aemeasurable
  have hfin := ENNReal.mul_ne_top (ENNReal.mul_ne_top hc (ENNReal.pow_ne_top (n := N) hC))
    (ENNReal.rpow_ne_top_of_nonneg (show 0 ≤ γ/2 by positivity)
      (by simp : (↑(N+M).factorial : ℝ≥0∞) ≠ ⊤))
  have hi : (∫⁻ x, F x ∂μ) ≠ ⊤ := (lt_of_le_of_lt (hh N) hfin.lt_top).ne
  have hae := ae_lt_top' hmeas hi
  refine ⟨hae, integrable_toReal_of_lintegral_ne_top hmeas hi, ?_⟩
  rw [integral_toReal hmeas hae]
  simpa only [F, μ, integrand, ENNReal.toReal_mul, ENNReal.toReal_pow, ← ENNReal.toReal_rpow,
    ENNReal.toReal_natCast] using ENNReal.toReal_mono hfin (hh N)

end Toda.NN
