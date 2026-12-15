module

public import TodaProduct.Application
public import TodaProduct.CanonicalTrace

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

/-- Lidskii's formula with algebraic multiplicities for a trace-class operator. -/
theorem lidskii (h : Summable A.singularValue) :
    HasSum (fun μ : ℂ => (mult A μ : ℂ) * μ) (Schatten.trace A) :=
  lidskii_of_product (eigen_sum h) h (determinant h)

/-- The logarithmic derivative away from zeros of the coupling determinant. -/
theorem log_derivative (h : Summable A.singularValue) {z : ℂ}
    (a : Det.detOneAdd (z • A) ≠ 0) :
    HasSum (fun μ : ℂ => (mult A μ : ℂ) * (μ / (1 + z * μ)))
      (logDeriv (Mult.coupling A) z) := by
  change Mult.coupling A z ≠ 0 at a
  rw [determinant h] at a ⊢
  exact canonical_logDeriv (eigen_sum h) a

theorem no_eigenvalues (h : Summable A.singularValue)
    (a : ∀ μ : ℂ, μ ≠ 0 → ¬ Module.End.HasEigenvalue A.toLinearMap μ) :
    (∀ z : ℂ, Det.detOneAdd (z • A) = 1) ∧ Schatten.trace A = 0 := by
  have b (μ : ℂ) : mult A μ = 0 := by
    by_contra e
    obtain ⟨p,q⟩ := (mult_iff h μ).mp e
    exact a μ p q
  constructor
  · intro z
    simpa [b] using (hasProd h z).tprod_eq.symm
  · simpa [b] using (lidskii h).tsum_eq.symm

end Toda.ProdDet
