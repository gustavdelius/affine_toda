module

public import TodaMultiplicity.Jacobi
public import TodaMultiplicity.RankCoupling

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Module
variable {K : E →L[ℂ] E} {z μ : ℂ}

/-- The zero at a nonzero coupling counts generalized eigenvectors of K
at its negative reciprocal, including the nonsemisimple part. -/
theorem coupling_order (h : Summable K.singularValue) (hz : z ≠ 0) :
    FiniteDimensional ℂ (Module.End.maxGenEigenspace K.toLinearMap (-(z⁻¹))) ∧
    meromorphicOrderAt (coupling K) z =
      (finrank ℂ (Module.End.maxGenEigenspace K.toLinearMap (-(z⁻¹))) : WithTop ℤ) := by
  obtain ⟨ρ,c⟩ := (coupling_projection h z).exists
  have e := c.range_eq (S := Module.End.maxGenEigenspace K.toLinearMap (-(z⁻¹)))
    (fun x => (coupling_root K z hz x).symm)
  rw [← e]
  exact ⟨c.finite,c.order⟩

theorem eigenvalue_order (h : Summable K.singularValue) (hm : μ ≠ 0) :
    FiniteDimensional ℂ (Module.End.maxGenEigenspace K.toLinearMap μ) ∧
    meromorphicOrderAt (fun z : ℂ => Det.detOneAdd (z • K)) (-(μ⁻¹)) =
      (finrank ℂ (Module.End.maxGenEigenspace K.toLinearMap μ) : WithTop ℤ) := by
  have t := coupling_order h (neg_ne_zero.mpr (inv_ne_zero hm))
  have e : -((-(μ⁻¹))⁻¹) = μ := by field_simp
  rw [e] at t
  exact t

end Toda.Mult
