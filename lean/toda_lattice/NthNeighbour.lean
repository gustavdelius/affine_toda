import RadiusRegular

open Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN
variable {P D γ : ℝ} {m N : ℕ}

theorem nth_nonneg (hD : 0 < D) (x : Fin N → Point P) (i : Fin N) :
    0 ≤ nthRadius D m distance x i := by
  have hh : nthRadius D m distance x i ∈
      insert D (((univ.erase i).powersetCard m).image (outer distance x i)) := min'_mem _ _
  rcases mem_insert.mp hh with h|h
  · exact hD.le.trans_eq h.symm
  obtain ⟨s,_,he⟩ := mem_image.mp h
  exact (le_max' _ _ (mem_insert_self _ _)).trans_eq he

theorem nth_neighbour_integral (P L : ℝ) [Fact (0 < P)] (hL : 0 < L)
    (hD : 0 < D) (hm : 0 < m) (hg : 0 ≤ γ) (hu : γ < 2*m/(m+1)) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ N : ℕ,
      let F := fun x : Fin N → Point P => ∏ i, (D/nthRadius D m distance x i)^γ
      Integrable F (area P L N) ∧ (∫ x, F x ∂area P L N) ≤ C^N * (N.factorial:ℝ)^(γ/2) := by
  obtain ⟨C,hc,hh⟩ := cylinder_nth (P := P) L hL hD hm hg hu
  refine ⟨C.toReal, ENNReal.toReal_nonneg, ?_⟩
  intro N F
  let G := fun x : Fin N → Point P => ∏ i, ENNReal.ofReal ((D/nthRadius D m distance x i)^γ)
  have hmeas : AEMeasurable G (area P L N) := by
    apply Measurable.aemeasurable
    apply Finset.measurable_prod
    intro i _
    exact (Measurable.pow (measurable_const.div (radius_continuous D m i).measurable)
      measurable_const).ennreal_ofReal
  have he : F = fun x => (G x).toReal := by
    funext x
    unfold G F
    rw [ENNReal.toReal_prod]
    apply prod_congr rfl
    intro i _
    exact (ENNReal.toReal_ofReal (Real.rpow_nonneg
      (div_nonneg hD.le (nth_nonneg hD x i)) γ)).symm
  have hf := ENNReal.mul_ne_top (ENNReal.pow_ne_top (n := N) hc)
    (ENNReal.rpow_ne_top_of_nonneg (show 0 ≤ γ/2 by positivity)
      (by simp : (N.factorial:ℝ≥0∞) ≠ ⊤))
  have hi : (∫⁻ x, G x ∂area P L N) ≠ ⊤ := ne_top_of_le_ne_top hf (hh N)
  rw [he]
  refine ⟨integrable_toReal_of_lintegral_ne_top hmeas hi,?_⟩
  rw [integral_toReal hmeas (ae_lt_top' hmeas hi)]
  simpa only [G, ENNReal.toReal_mul, ENNReal.toReal_pow, ← ENNReal.toReal_rpow,
    ENNReal.toReal_natCast] using ENNReal.toReal_mono hf (hh N)

end Toda.NN
