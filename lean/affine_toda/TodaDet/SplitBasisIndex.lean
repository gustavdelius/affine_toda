module

public import Mathlib.Analysis.InnerProductSpace.l2Space
public import Mathlib.Analysis.InnerProductSpace.Continuous

/-! A countable orthonormal expansion in a separable Hilbert space,
reindexed in the lowest universe by a subset of the natural numbers. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Topology
open scoped Classical

theorem coordinates (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] [SecondCountableTopology E] :
    ∃ (ι : Type) (v : ι → E), Countable ι ∧ Orthonormal ℂ v ∧
      ∀ x y : E, HasSum (fun i => inner ℂ x (v i) * inner ℂ (v i) y) (inner ℂ x y) := by
  obtain ⟨w,b,h⟩ := exists_hilbertBasis ℂ E
  have cb : Continuous (fun i : w => b i) := by
    change Continuous (⇑b)
    rw [h]
    exact continuous_subtype_val
  have : DiscreteTopology w := by
    refine discreteTopology_iff_isOpen_singleton.mpr fun i => ?_
    have e : ({i} : Set w) = {j : w | inner ℂ (b i) (b j) ≠ 0} := by
      ext j
      simp [orthonormal_iff_ite.mp b.orthonormal,eq_comm]
    rw [e]
    exact isOpen_ne_fun (continuous_const.inner cb) continuous_const
  have : Countable w := TopologicalSpace.separableSpace_iff_countable.mp inferInstance
  obtain ⟨g,hg⟩ := Countable.exists_injective_nat w
  let e := (Equiv.ofInjective g hg).symm
  exact ⟨Set.range g,b ∘ e,inferInstance,b.orthonormal.comp e e.injective,
    fun x y => e.hasSum_iff.mpr (b.hasSum_inner_mul_inner x y)⟩

end Toda.SplitDet
