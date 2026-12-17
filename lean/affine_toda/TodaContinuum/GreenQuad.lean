module

public import TodaContinuum.GreenGrid
public import Mathlib.MeasureTheory.Integral.DominatedConvergence
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
public import Mathlib.Topology.ContinuousMap.Compact

/-! Convergence in the uniform norm in one spatial parameter, and
scalar convergence for cut-dependent readouts. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

theorem converge {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    (m : Mesh μ A x label) {f : ℝ → E} {B : ℝ}
    (hf : ∀ᵐ y ∂μ, ContinuousAt f y) (b : ∀ t ∈ Set.Icc (-A) A, ‖f t‖ ≤ B) :
    Tendsto (fun n => ∑ i, weight μ (label n) i • f (x n i)) atTop (𝓝 (∫ y, f y ∂μ)) := by
  have eq (n) := quad (μ := μ) (m.meas n) (fun i => f (x n i))
  simp_rw [eq]
  apply tendsto_integral_of_dominated_convergence (fun _ => B)
  · intro n
    have i : Integrable (fun j => f (x n j)) (μ.map (label n)) := Integrable.of_finite
    exact i.aestronglyMeasurable.comp_measurable (m.meas n)
  · exact integrable_const B
  · exact fun n => ae_of_all _ fun y => b _ (m.inside n (label n y))
  · filter_upwards [hf,m.converge] with y h t using h.tendsto.comp t

theorem uniform (m : Mesh μ A x label) {F : ℝ → ℝ → ℂ}
    (c : Continuous (Function.uncurry F)) :
    ∃ e : ℕ → ℝ, Tendsto e atTop (𝓝 0) ∧ (∀ n, 0 ≤ e n) ∧
    ∀ n t, t ∈ Set.Icc (-A) A →
      ‖(∑ i, (weight μ (label n) i : ℂ) * F t (x n i)) - ∫ y, F t y ∂μ‖ ≤ e n := by
  let f : ℝ → C(Set.Icc (-A) A, ℂ) := fun y =>
    ⟨fun t => F t y, c.comp (continuous_subtype_val.prodMk continuous_const)⟩
  have cf : Continuous f := ContinuousMap.continuous_of_continuous_uncurry f
    (c.comp ((continuous_subtype_val.comp continuous_snd).prodMk continuous_fst))
  obtain ⟨B,b⟩ := (isCompact_Icc (a := -A) (b := A)).exists_bound_of_continuousOn cf.continuousOn
  have h := converge m (ae_of_all μ fun _ => cf.continuousAt) b
  have a : Integrable f μ := Integrable.of_bound cf.aestronglyMeasurable B
    ((support m).mono fun t ht => b t ht)
  refine ⟨_,tendsto_iff_norm_sub_tendsto_zero.mp h,?_,?_⟩
  · exact fun _ => norm_nonneg _
  intro n t ht
  let y : Set.Icc (-A) A := ⟨t,ht⟩
  have e : (∑ i, weight μ (label n) i • f (x n i)) y =
      ∑ i, (weight μ (label n) i : ℂ) * F t (x n i) := by
    have q := map_sum (ContinuousMap.evalCLM ℝ y)
      (fun i => weight μ (label n) i • f (x n i)) Finset.univ
    simpa only [ContinuousMap.evalCLM_apply,ContinuousMap.smul_apply,Complex.real_smul] using! q
  have v := ((∑ i, weight μ (label n) i • f (x n i)) - (∫ u, f u ∂μ)).norm_coe_le_norm y
  rw [ContinuousMap.sub_apply,e,ContinuousMap.integral_apply a] at v
  exact v

end Toda.Green
