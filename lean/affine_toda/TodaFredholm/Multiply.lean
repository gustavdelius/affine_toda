module

public import TodaFredholm.Product
public import TodaFredholm.Atom

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Det

/-- Compressing a product inserts a projection between the two factors.
Use the same atomic measure for the moving and fixed second family. -/
theorem det_mul (ha : Summable A.singularValue) (hb : Summable B.singularValue) :
    detOneAdd (A + (1 + A).comp B) = detOneAdd A * detOneAdd B := by
  obtain ⟨ι,u,v,ci,ni,sa,ta,_⟩ := controlled_expansion ha
  obtain ⟨κ,r,t,ck,nk,sb,tb,_⟩ := controlled_expansion hb
  let _ : TopologicalSpace (ι ⊕ κ) := ⊥
  have : DiscreteTopology (ι ⊕ κ) := ⟨rfl⟩
  let _ : MeasurableSpace (ι ⊕ κ) := borel (ι ⊕ κ)
  have : BorelSpace (ι ⊕ κ) := ⟨rfl⟩
  let w := Sum.elim (fun j => ‖u j‖ * ‖v j‖) (fun j => ‖r j‖ * ‖t j‖)
  have sw : Summable w := ⟨_,HasSum.sum (f := w) sa.hasSum sb.hasSum⟩
  have pw : ∀ i, 0 ≤ w i := by rintro (i|i) <;> exact mul_nonneg (norm_nonneg _) (norm_nonneg _)
  obtain ⟨μ,fin,int⟩ := NuclearDet.atomic pw sw
  let e := (exists_hilbertBasis ℂ E).choose_spec.choose
  have := basis_countable e
  let S := fun s => 1 + A.comp (projection e s)
  let U := fun L : E →L[ℂ] E =>
    Sum.elim (fun j => direction (u j)) (fun j => L (direction (r j)))
  let V := Sum.elim (fun j => direction (v j)) (fun j => direction (t j))
  have d : 1 ≤ 1 + ‖A‖ := le_add_of_nonneg_right (norm_nonneg _)
  have bv : ∀ i, ‖V i‖ ≤ 1 := by rintro (i|i) <;> exact direction_bound _
  have b : ∀ i, ‖U (1 + A) i‖ ≤ 1 + ‖A‖ := by
    rintro (i|i)
    · exact (direction_bound _).trans d
    · change ‖direction (r i) + A (direction (r i))‖ ≤ _
      exact (norm_add_le _ _).trans (add_le_add (direction_bound _) ((A.le_opNorm _).trans
        (mul_le_of_le_one_right (norm_nonneg _) (direction_bound _))))
  have bs : ∀ s i, ‖U (S s) i‖ ≤ 1 + ‖A‖ := by
    rintro s (i|i)
    · exact (direction_bound _).trans d
    · exact shift_bound A e s (direction_bound _)
  have l : ∀ i, Tendsto (fun s => U (S s) i) atTop (𝓝 (U (1 + A) i)) := by
    rintro (i|i)
    · exact tendsto_const_nhds
    · simpa only [U,S,Sum.elim_inr,add_apply,ContinuousLinearMap.comp_apply,
        one_apply_eq_self,projection_apply,Function.comp_apply] using!
        (tendsto_const_nhds (x := direction (r i))).add
          ((A.continuous.tendsto _).comp (Feature.proj_limit e (direction (r i))))
  have p := moving int d (u := fun _ => U (1+A)) (fun _ => b) bv
    (fun _ => tendsto_const_nhds) (fun _ => pair_entry ta tb (1+A)) e
  have q := moving int d bs bv l (fun s => pair_entry ta tb (S s)) e
  exact p.limUnder_eq.trans (tendsto_nhds_unique q
    (((section_limit ha e).mul (section_limit hb e)).congr'
      (Eventually.of_forall fun s => (finite_mul A B e s).symm)))

end Toda.Fred
