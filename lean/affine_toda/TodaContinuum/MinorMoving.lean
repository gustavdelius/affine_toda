module

public import TodaContinuum.Series
public import TodaContinuum.MinorUniform

/-! Vary the spectral parameter at the same time as the sites. The
dominated bound is needed only locally and only on the sampled values. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm Toda.Pais
variable {α : Type*} [MeasurableSpace α] [TopologicalSpace α]
    {μ : Measure α} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}
    {β : Type*} [TopologicalSpace β] {K : β → α → α → ℂ} {U : Set β}

omit [MeasurableSpace α] in
theorem moving {k : ℕ} (c : ContinuousOn (fun t : β × α × α => K t.1 t.2.1 t.2.2)
    (U ×ˢ Set.univ)) {z : β} (hz : z ∈ U)
    {Y : ℕ → Fin k → α} {y : Fin k → α} (hy : Tendsto Y atTop (𝓝 y)) :
    Tendsto (fun t : ℕ × β => integrand (K t.2) (Y t.1))
      (atTop ×ˢ 𝓝[U] z) (𝓝 (integrand (K z) y)) := by
  have m : Tendsto (fun t : ℕ × β => sample (K t.2) (Y t.1))
      (atTop ×ˢ 𝓝[U] z) (𝓝 (sample (K z) y)) := by
    refine tendsto_pi_nhds.mpr fun i => tendsto_pi_nhds.mpr fun j => ?_
    have xi := (tendsto_pi_nhds.mp hy i).comp (tendsto_fst (g := 𝓝[U] z))
    have xj := (tendsto_pi_nhds.mp hy j).comp (tendsto_fst (g := 𝓝[U] z))
    have u := (tendsto_snd (f := (atTop : Filter ℕ)) (g := 𝓝[U] z))
    have a := (u.mono_right nhdsWithin_le_nhds).prodMk_nhds (xi.prodMk_nhds xj)
    exact (c (z,y i,y j) ⟨hz,Set.mem_univ _⟩).tendsto.comp
      (tendsto_nhdsWithin_iff.mpr ⟨a,(u.eventually self_mem_nhdsWithin).mono
        fun _ h => ⟨h,Set.mem_univ _⟩⟩)
  have d : Continuous (fun A : Matrix (Fin k) (Fin k) ℂ => A.det) := continuous_id.matrix_det
  exact (d.tendsto _).comp m

theorem fixed_order [FirstCountableTopology β] (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : ContinuousOn (fun t : β × α × α => K t.1 t.2.1 t.2.2) (U ×ˢ Set.univ))
    (b : ∀ z ∈ U, ∃ D : ℝ, 0 ≤ D ∧ ∀ᶠ w in 𝓝[U] z, ∀ n i j, ‖K w (x n i) (x n j)‖ ≤ D)
    (k : ℕ) : Joint (fun n z =>
      minors (weighted (sample (K z) (x n)) (cell μ (label n))) k)
      (fun z => term μ (K z) k) U := by
  intro z hz
  obtain ⟨D,p,q⟩ := b z hz
  simp_rw [discrete _ _ (hl _)]
  unfold term
  apply Tendsto.div_const
  refine tendsto_integral_filter_of_dominated_convergence
    (fun _ => (Real.sqrt k)^k * D^k) ?_ ?_ (integrable_const _) ?_
  · refine Eventually.of_forall fun t => ?_
    have m : Measurable (fun y : Fin k → α => fun i => label t.1 (y i)) :=
      Measurable.of_eval fun i => (hl t.1).comp (measurable_pi_apply i)
    let g := fun f : Fin k → Fin (N t.1) => integrand (K t.2) (fun i => x t.1 (f i))
    exact ((measurable_of_finite g).comp m).aestronglyMeasurable
  · filter_upwards [tendsto_snd.eventually q] with t ht
    exact Eventually.of_forall fun y => hadamard _ p
      (fun i j => ht t.1 (label t.1 (y i)) (label t.1 (y j)))
  · filter_upwards [tuple_ae k hx] with y hy
    exact moving c hz hy

end Toda.Minor
