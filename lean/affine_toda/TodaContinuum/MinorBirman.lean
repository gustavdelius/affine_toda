module

public import TodaContinuum.MinorAnalytic
public import TodaContinuum.MinorKernelBound

/-! The analytic continuum determinant for factored matrix Green kernels. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory
variable {C F : Type*} [Fintype C] [DecidableEq C]
  {κ : ℂ → C → ℂ} {U : Set ℂ} {V₁ : ℝ → Matrix C F ℂ} {V₂ : ℝ → Matrix F C ℂ}
variable [TopologicalSpace F] [MeasurableSpace F]
  {μ : Measure (ℝ × F)} [IsFiniteMeasure μ] {N : ℕ → ℕ}
  {x : ∀ n, Fin (N n) → ℝ × F} {label : ∀ n, ℝ × F → Fin (N n)}

theorem birman (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (hu : IsOpen U) (hd : ∀ c, DifferentiableOn ℂ (fun z => κ z c) U)
    (hk : ∀ z ∈ U, ∀ c, 0 < (κ z c).re)
    (p : ∀ c, Continuous (fun t : ℝ × F => V₂ t.1 t.2 c))
    (q : ∀ c, Continuous (fun t : ℝ × F => V₁ t.1 c t.2))
    {B : ℝ} (hb : 0 ≤ B)
    (bp : ∀ n i c, ‖V₂ (x n i).1 (x n i).2 c‖ ≤ B)
    (bq : ∀ n i c, ‖V₁ (x n i).1 c (x n i).2‖ ≤ B) :
    AnalyticOnNhd ℂ (fun z => Fredholm.det μ (kernel κ V₁ V₂ z)) U ∧
    TendstoLocallyUniformlyOn (fun n z => Pais.sampled (κ z) (Pais.nystrom V₁ V₂
      (fun i => (x n i).1) (fun i => (x n i).2) (fun i => (Fredholm.cell μ (label n) i : ℂ))))
      (fun z => Fredholm.det μ (kernel κ V₁ V₂ z)) atTop U := by
  have c := kernel_cont hd hk p q
  have b := kernel_bound hd hk hb bp bq
  refine ⟨(analytic hl hx c b hu (kernel_diff hd hk)).1,?_⟩
  convert locally_uniform hl hx c b using 1
  funext n z
  exact mesh_eq κ V₁ V₂ (x n) (Fredholm.cell μ (label n)) z

end Toda.Minor
