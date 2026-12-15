module

public import TodaContinuum.MinorMoving

/-! Locally uniform convergence of the finite Fredholm determinant to the
continuum series for a varying kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm Toda.Pais
variable {α : Type*} [MeasurableSpace α] [TopologicalSpace α]
    {μ : Measure α} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}
    {β : Type*} [TopologicalSpace β] {K : β → α → α → ℂ} {U : Set β}

theorem joint_det [FirstCountableTopology β] (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : ContinuousOn (fun t : β × α × α => K t.1 t.2.1 t.2.2) (U ×ˢ Set.univ))
    (b : ∀ z ∈ U, ∃ D : ℝ, 0 ≤ D ∧ ∀ᶠ w in 𝓝[U] z, ∀ n i j, ‖K w (x n i) (x n j)‖ ≤ D) :
    Joint
      (fun n z => (1 + weighted (sample (K z) (x n)) (cell μ (label n))).det)
      (fun z => Fredholm.det μ (K z)) U := by
  let T := fun n z => weighted (sample (K z) (x n)) (cell μ (label n))
  have f (n z) : (1 + T n z).det = ∑' k, minors (T n z) k := by
    simpa using Pais.series (T n z) 1
  change Joint (fun n z => (1 + T n z).det) _ U
  simp_rw [f]
  apply Minor.series (A := fun n z => minors (T n z)) (a := fun z => term μ (K z))
    (fixed_order hl hx c b)
  intro z hz
  obtain ⟨D,p,q⟩ := b z hz
  refine ⟨_,Pais.majorant (mul_nonneg p (measureReal_nonneg (μ := μ) (s := Set.univ))),?_⟩
  filter_upwards [q] with w hw
  intro n k
  exact bound _ _ measureReal_nonneg p (Fredholm.cell_nn μ (label n))
    (Fredholm.mass (μ := μ) (hl n)).le (hw n) k

theorem locally_uniform [FirstCountableTopology β] (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : ContinuousOn (fun t : β × α × α => K t.1 t.2.1 t.2.2) (U ×ˢ Set.univ))
    (b : ∀ z ∈ U, ∃ D : ℝ, 0 ≤ D ∧ ∀ᶠ w in 𝓝[U] z, ∀ n i j, ‖K w (x n i) (x n j)‖ ≤ D) :
    TendstoLocallyUniformlyOn
      (fun n z => (1 + weighted (sample (K z) (x n)) (cell μ (label n))).det)
      (fun z => Fredholm.det μ (K z)) atTop U := by
  exact locally (joint_det hl hx c b)

end Toda.Minor
