module

public import TodaHeat.LaplaceTrace
public import TodaHeat.LaplaceTracePlane
public import TodaSheet.Local

/-! A canonical choice of partial traces for the physical resolvent. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory
open Toda.Modal (plane)
variable {h : ℕ} [NeZero h] {α : Type*}
  [TopologicalSpace α] [MeasurableSpace α] [BorelSpace α]
  [SecondCountableTopology α] {μ : Measure α} [IsFiniteMeasure μ]
  {u : α → plane h} {v : α → plane h →L[ℂ] ℂ} {K : α → α → ℂ}
  {A : plane h →L[ℂ] plane h}

theorem plane_trace_limit (k : Minor.Good K) (cu : Continuous u)
    (cv : Continuous v) (bu : ∃ B : ℝ, ∀ x, ‖u x‖ ≤ B) (bv : ∃ B : ℝ, ∀ x, ‖v x‖ ≤ B)
    (hA : ∀ f, A f = (∫ x, v x f • u x ∂μ) - ∫ x, ∫ y, (K x y * v y f) • u x ∂μ ∂μ) :
    Tendsto (fun n => (planeTrace h).tr n A) atTop
      (𝓝 ((∫ x, v x (u x) ∂μ) - ∫ x, ∫ y, K x y * v y (u x) ∂μ ∂μ)) := by
  have := Sheet.complete h
  exact trace_limit (planeTrace h) k cu cv bu bv hA

end Toda.Heat
