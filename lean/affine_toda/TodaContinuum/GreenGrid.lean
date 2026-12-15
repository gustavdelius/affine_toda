module

public import TodaResolvent.PaisLimit
public import Mathlib.MeasureTheory.Integral.Bochner.SumMeasure
public import Mathlib.MeasureTheory.MeasurableSpace.Instances

/-! Positive quadrature weights on finite meshes. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

abbrev grid {C : Type*} (P Q : C → ℝ → ℂ) {n : ℕ} (x : Fin n → ℝ) (w : Fin n → ℝ) :
    Grid C where
  n := n
  x := x
  P := Matrix.of (fun i c => P c (x i))
  Q := Matrix.of (fun c i => Q c (x i) * w i)

def weight (μ : Measure ℝ) {n : ℕ} (label : ℝ → Fin n) (i : Fin n) :=
  μ.real (label ⁻¹' {i})

structure Mesh (μ : Measure ℝ) {N : ℕ → ℕ} (A : ℝ)
    (x : ∀ n, Fin (N n) → ℝ) (label : ∀ n, ℝ → Fin (N n)) : Prop where
  inside : ∀ n i, x n i ∈ Set.Icc (-A) A
  meas : ∀ n, Measurable (label n)
  converge : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y)

omit [IsFiniteMeasure μ] in
theorem weight_nn {n : ℕ} (μ : Measure ℝ) (l : ℝ → Fin n) (i : Fin n) :
    0 ≤ weight μ l i := measureReal_nonneg

theorem quad {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    {n : ℕ} {l : ℝ → Fin n} (hl : Measurable l) (f : Fin n → E) :
    ∑ i, weight μ l i • f i = ∫ y, f (l y) ∂μ := by
  have I : Integrable f (μ.map l) := Integrable.of_finite
  rw [← integral_map hl.aemeasurable I.aestronglyMeasurable, integral_fintype I]
  simp [weight,measureReal_def,Measure.map_apply hl]

theorem mass {n : ℕ} {l : ℝ → Fin n} (hl : Measurable l) :
    ∑ i, weight μ l i = μ.real Set.univ := by
  simpa using quad (μ := μ) hl (fun _ => (1:ℝ))

omit [IsFiniteMeasure μ] in
theorem support (m : Mesh μ A x label) : ∀ᵐ y ∂μ, y ∈ Set.Icc (-A) A := by
  filter_upwards [m.converge] with y hy
  exact isClosed_Icc.mem_of_tendsto hy (Eventually.of_forall fun n => m.inside _ _)

end Toda.Green
