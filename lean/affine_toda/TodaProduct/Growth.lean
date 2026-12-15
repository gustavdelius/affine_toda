module

public import TodaMultiplicity.Coupling

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

/-- An entire function with arbitrarily small exponential bounds. -/
def Minimal (f : ℂ → ℂ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ C : ℝ, 0 ≤ C ∧ ∀ z, ‖f z‖ ≤ Real.exp (C + ε * ‖z‖)

/-- Only the nonzero eigenvalues enter the Fredholm product. -/
def mult (K : E →L[ℂ] E) (μ : ℂ) : ℕ :=
  if μ = 0 then 0 else Module.finrank ℂ (Module.End.maxGenEigenspace K.toLinearMap μ)

end Toda.ProdDet
