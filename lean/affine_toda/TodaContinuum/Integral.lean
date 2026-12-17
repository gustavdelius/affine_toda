module

public import TodaContinuum.GreenGrid
public import Mathlib.MeasureTheory.Constructions.Pi
public import Mathlib.MeasureTheory.Integral.DominatedConvergence

/-! A k-fold integral on the quantized space is a weighted tuple sum. -/
@[expose] public section
noncomputable section
namespace Toda.Fredholm
open Filter Topology MeasureTheory Toda.Green Toda.Pais
variable {α : Type*} [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ] {N : ℕ → ℕ}
    {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

abbrev product (μ : Measure α) (k : ℕ) := Measure.pi (fun _ : Fin k => μ)

def cell (μ : Measure α) {n : ℕ} (l : α → Fin n) (i : Fin n) := μ.real (l ⁻¹' {i})

theorem cell_nn {n : ℕ} (μ : Measure α) (l : α → Fin n) (i : Fin n) :
    0 ≤ cell μ l i := measureReal_nonneg

theorem mass {n : ℕ} {l : α → Fin n} (hl : Measurable l) :
    ∑ i, cell μ l i = μ.real Set.univ := by
  have e := integral_fintype (μ := μ.map l) (f := fun _ => (1:ℝ)) Integrable.of_finite
  symm
  simpa [cell,Measure.real,Measure.map_apply hl] using e

theorem tuple {n k : ℕ} {l : α → Fin n} (hl : Measurable l) (F : (Fin k → Fin n) → ℂ) :
    (∫ y, F (fun i => l (y i)) ∂product μ k) =
      ∑ u : Fin k → Fin n, (∏ i, (cell μ l (u i) : ℂ)) * F u := by
  let g := fun y : Fin k → α => fun i => l (y i)
  have mg : Measurable g := Measurable.of_eval fun i => hl.comp (measurable_pi_apply i)
  have eq : (product μ k).map g = Measure.pi (fun _ : Fin k => μ.map l) :=
    Measure.pi_map_pi (μ := fun _ : Fin k => μ) (f := fun _ => l) (fun _ => hl.aemeasurable)
  rw [← integral_map (μ := product μ k) (f := F) mg.aemeasurable
    (Integrable.of_finite.aestronglyMeasurable),eq,integral_fintype Integrable.of_finite]
  apply Finset.sum_congr rfl
  intro u _
  simp only [Measure.real,Measure.pi_singleton,ENNReal.toReal_prod,
    Measure.map_apply hl (measurableSet_singleton _),cell,Complex.real_smul,Complex.ofReal_prod]

theorem tuple_ae [TopologicalSpace α] (k : ℕ)
    (h : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y)) :
    ∀ᵐ y ∂product μ k, Tendsto (fun n i => x n (label n (y i))) atTop (𝓝 y) := by
  have t : ∀ᵐ y ∂product μ k, ∀ i, Tendsto (fun n => x n (label n (y i))) atTop (𝓝 (y i)) :=
    eventually_all.mpr fun i => (Measure.tendsto_eval_ae_ae (μ := fun _ : Fin k => μ)
      (i := i)).eventually h
  exact t.mono fun _ p => tendsto_pi_nhds.mpr p

end Toda.Fredholm
