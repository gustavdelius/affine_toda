module

public import TodaProduct.Result
public import TodaWell.SpectrumProduct

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Module.End

theorem mult_iff (h : Summable A.singularValue) (μ : ℂ) :
    mult A μ ≠ 0 ↔ μ ≠ 0 ∧ HasEigenvalue A.toLinearMap μ := by
  by_cases hm : μ = 0
  · simp [mult,hm]
  have := (Mult.eigenvalue_order h hm).1
  rw [mult,ite_eq_right hm,ne_eq,Submodule.finrank_eq_zero,and_iff_right hm]
  change HasUnifEigenvalue A.toLinearMap μ ⊤ ↔ HasUnifEigenvalue A.toLinearMap μ 1
  exact ⟨HasUnifEigenvalue.lt zero_lt_one, HasUnifEigenvalue.lt (by simp)⟩

theorem countable_copies (h : Summable A.singularValue) :
    Countable (Σ μ, Fin (mult A μ)) := by
  have b := (copies_sum (eigen_sum h)).countable_support
  have e : Function.support (fun i : Σ μ, Fin (mult A μ) => ‖i.1‖) = univ := by
    refine eq_univ_of_forall fun i => norm_ne_zero_iff.mpr ?_
    exact ((mult_iff h i.1).mp (Nat.ne_of_gt (Fin.pos i.2))).1
  rw [e] at b
  exact countable_univ_iff.mp b

/-- The spectral argument in TodaWell can use the intrinsic determinant. -/
theorem eigenProduct (h : Summable A.singularValue) :
    Well.EigenProduct A (Det.detOneAdd A) := by
  refine ⟨h,Σ μ, Fin (mult A μ),fun i => i.1,?_,repeated h⟩
  intro μ hm e
  exact ⟨⟨μ,⟨0,Nat.pos_of_ne_zero ((mult_iff h μ).mpr ⟨hm,e⟩)⟩⟩,rfl⟩

end Toda.ProdDet
