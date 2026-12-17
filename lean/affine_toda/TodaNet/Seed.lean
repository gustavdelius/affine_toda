module

public import TodaProof.WeakRoots

/-! A head and one obstruction to extending a simple bound state.
The outgoing channel may be different from the incoming channel. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum
variable {ι : Type*} [Fintype ι]

structure Seed (V : ℝ → ι → ι → ℂ) (z : ℂ) (p : ℕ) (k t : ℂ) (e f : ι → ℂ) where
  u : FieldVec ι
  v : FieldVec ι
  small : p ≤ 1
  smooth : u ∈ twice ι
  left : u ∈ square ι leftMeasure
  solves : op V z u = 0
  smoothV : v ∈ twice ι
  leftV : v ∈ square ι leftMeasure
  zero : p = 0 → v = u
  one : p = 1 → u ∈ square ι volume ∧ op V z v = u
  incoming : ∀ i, Tendsto (fun x : ℝ => exp (-k*x) * u i x) atBot (𝓝 (e i))
  outgoing : ∃ (G : FieldVec ι) (b : ℂ), b ≠ 0 ∧
    (∀ i, MemLp (fun x => v i x - b * G i x) 2 rightMeasure) ∧
    ∀ i, Tendsto (fun x : ℝ => exp (-t*x) * G i x) atTop (𝓝 (f i))

end Toda.SimpleNet
