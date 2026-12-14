import SmallCoupling
import Mathlib.MeasureTheory.Function.UniformIntegrable
open MeasureTheory Filter Topology
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda

variable {X : Type} [MeasurableSpace X] {μ : Measure X} [IsFiniteMeasure μ]
  {F : ℕ → X → ℝ} {g : X → ℝ}

/-- A uniform real moment of any order strictly above one suffices. -/
theorem moment_ui {s B : ℝ} (hs : 0 < s) (hm : ∀ k, StronglyMeasurable (F k))
    (hi : ∀ k, Integrable (fun x => ‖F k x‖ ^ (s+1)) μ)
    (hb : ∀ k, (∫ x, ‖F k x‖ ^ (s+1) ∂μ) ≤ B) : UniformIntegrable F 1 μ := by
  apply uniformIntegrable_of le_rfl (by simp) (fun k => (hm k).aestronglyMeasurable)
  intro ε hε
  by_cases htop : ε = ⊤
  · exact ⟨0, fun _ => htop.symm ▸ le_top⟩
  obtain ⟨C,hC,h⟩ := ((eventually_gt_atTop (0:ℝ)).and
    ((tendsto_rpow_atTop hs).eventually (eventually_ge_atTop (B / ε.toReal)))).exists
  refine ⟨⟨C,hC.le⟩, fun k => ?_⟩
  let u := fun x => ‖F k x‖ ^ (s+1) / C ^ s
  have hu : Integrable u μ := (hi k).div_const _
  have hp (x) : 0 ≤ u x := by unfold u; positivity
  have hd : ∀ x, ‖({x | (⟨C,hC.le⟩ : NNReal) ≤ ‖F k x‖₊}.indicator (F k)) x‖ ≤ ‖u x‖ := by
    intro x
    rw [Real.norm_eq_abs (u x), abs_of_nonneg (hp x)]
    by_cases ht : x ∈ {x | (⟨C,hC.le⟩ : NNReal) ≤ ‖F k x‖₊}
    · have ht' : C ≤ ‖F k x‖ := ht
      rw [Set.indicator_of_mem ht]
      unfold u
      rw [le_div_iff₀ (by positivity), Real.rpow_add_one (hC.trans_le ht').ne', mul_comm]
      exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hC.le ht' hs.le) (norm_nonneg _)
    · rw [Set.indicator_of_notMem ht, norm_zero]
      exact hp _
  refine (eLpNorm_mono ((hm k).aestronglyMeasurable.indicator (measurableSet_le measurable_const (hm k).measurable.nnNorm)) hd).trans ?_
  rw [eLpNorm_one_eq_lintegral_eNorm hu.aestronglyMeasurable]
  simp_rw [← ofReal_norm]
  rw [← ofReal_integral_eq_lintegral_ofReal hu.norm (Eventually.of_forall (fun _ => norm_nonneg _))]
  simp_rw [Real.norm_eq_abs, abs_of_nonneg (hp _)]
  unfold u
  rw [integral_div]
  apply (ENNReal.ofReal_le_iff_le_toReal htop).mpr
  rw [div_le_iff₀ (by positivity)]
  have he : 0 < ε.toReal := ENNReal.toReal_pos hε.ne' htop
  exact (hb k).trans (by rw [mul_comm]; exact (div_le_iff₀ he).mp h)

theorem vitali (hui : UniformIntegrable F 1 μ)
    (ht : ∀ᵐ x ∂μ, Tendsto (fun k => F k x) atTop (𝓝 (g x))) :
    Integrable g μ ∧ Tendsto (fun k => ∫ x, F k x ∂μ) atTop (𝓝 (∫ x, g x ∂μ)) := by
  have hg := hui.integrable_of_ae_tendsto ht
  have hf (k) := memLp_one_iff_integrable.mp (hui.memLp k)
  have he := tendsto_Lp_finite_of_tendsto_ae le_rfl (by simp)
    hui.aestronglyMeasurable (memLp_one_iff_integrable.mpr hg) hui.unifIntegrable ht
  refine ⟨hg, tendsto_integral_of_L1 g hg.aestronglyMeasurable (Eventually.of_forall hf) ?_⟩
  apply he.congr'
  filter_upwards with k
  exact eLpNorm_one_eq_lintegral_eNorm ((hf k).sub hg).aestronglyMeasurable

end Toda
