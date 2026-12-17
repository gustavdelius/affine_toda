module

public import TodaContinuum.MinorLimit
public import TodaResolvent.RieszJacobi

/-! The spectral derivative and the trace of the differentiated Nyström
matrix. The limit is taken at every point off the zero set. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
open scoped Matrix.Norms.Elementwise
variable {α : Type*} {K : ℂ → α → α → ℂ} {U : Set ℂ}

def family (K : ℂ → α → α → ℂ) {n : ℕ} (s : Fin n → α) (w : Fin n → ℝ) (z : ℂ) :=
  1 + weighted (sample (K z) s) w

theorem differentiable (d : ∀ r t, DifferentiableOn ℂ (fun z => K z r t) U)
    {n : ℕ} (s : Fin n → α) (w : Fin n → ℝ) :
    DifferentiableOn ℂ (family K s w) U := by
  have e : family K s w = fun z =>
      1 + ∑ i, ∑ j, (K z (s i) (s j) * (w j : ℂ)) • Matrix.single i j (1:ℂ) := by
    funext z
    simp only [family, Matrix.smul_single, smul_eq_mul, mul_one]
    exact congrArg (1 + ·) (Matrix.matrix_eq_sum_single (weighted (sample (K z) s) w))
  rw [e]
  apply DifferentiableOn.const_add
  refine DifferentiableOn.fun_sum fun i _ => DifferentiableOn.fun_sum fun j _ => ?_
  exact ((d _ _).mul_const _).smul_const _

variable [MeasurableSpace α] [TopologicalSpace α]
    {μ : Measure α} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

theorem analytic (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : ContinuousOn (fun t : ℂ × α × α => K t.1 t.2.1 t.2.2) (U ×ˢ Set.univ))
    (b : ∀ z ∈ U, ∃ D : ℝ, 0 ≤ D ∧ ∀ᶠ w in 𝓝[U] z, ∀ n i j, ‖K w (x n i) (x n j)‖ ≤ D)
    (hu : IsOpen U) (d : ∀ r t, DifferentiableOn ℂ (fun z => K z r t) U) :
    AnalyticOnNhd ℂ (fun z => Fredholm.det μ (K z)) U ∧
    TendstoLocallyUniformlyOn
      (fun n => deriv (fun z => (family K (x n) (cell μ (label n)) z).det))
      (deriv (fun z => Fredholm.det μ (K z))) atTop U := by
  have h := locally_uniform hl hx c b
  have q : ∀ᶠ n in atTop,
      DifferentiableOn ℂ (fun z => (family K (x n) (cell μ (label n)) z).det) U :=
    Eventually.of_forall fun n z hz => (Riesz.det_smooth _).comp_differentiableWithinAt z
      (differentiable d (x n) (cell μ (label n)) z hz)
  exact ⟨(h.differentiableOn q hu).analyticOnNhd hu,h.deriv q hu⟩

theorem trace_limit (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : ContinuousOn (fun t : ℂ × α × α => K t.1 t.2.1 t.2.2) (U ×ˢ Set.univ))
    (b : ∀ z ∈ U, ∃ D : ℝ, 0 ≤ D ∧ ∀ᶠ w in 𝓝[U] z, ∀ n i j, ‖K w (x n i) (x n j)‖ ≤ D)
    (hu : IsOpen U) (d : ∀ r t, DifferentiableOn ℂ (fun z => K z r t) U)
    {z : ℂ} (hz : z ∈ U) (nz : Fredholm.det μ (K z) ≠ 0) :
    Tendsto (fun n =>
      ((family K (x n) (cell μ (label n)) z)⁻¹ * deriv (family K (x n) (cell μ (label n))) z).trace)
      atTop (𝓝 (logDeriv (fun w => Fredholm.det μ (K w)) z)) :=
  Riesz.jacobi_limit (fun n => family K (x n) (cell μ (label n))) hu hz nz
    (Eventually.of_forall fun n => differentiable d (x n) (cell μ (label n))) (locally_uniform hl hx c b)

end Toda.Minor
