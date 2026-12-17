module

public import TodaFredholm.Moving
public import Mathlib.Analysis.InnerProductSpace.Adjoint

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Det
variable {β ι κ : Type}

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem finite_mul (A B : E →L[ℂ] E) (e : HilbertBasis β ℂ E) (s : Finset β) :
    sectionDet (A + (1 + A.comp (projection e s)).comp B) e s =
      sectionDet A e s * sectionDet B e s := by
  unfold sectionDet
  rw [← Matrix.det_mul,add_mul,one_mul,mul_add,mul_one]
  congr 1
  ext i j
  simp only [Matrix.add_apply,Matrix.of_apply,Matrix.mul_apply,add_apply,
    ContinuousLinearMap.comp_apply,one_apply_eq_self,projection_apply,
    Feature.proj,map_sum,map_smul,inner_add_right,inner_sum,inner_smul_right]
  simp_rw [mul_comm (inner ℂ _ (B _))]
  ring

omit [SecondCountableTopology E] in
theorem pair_entry {u v : ι → E} {r t : κ → E}
    (ha : HasSum (fun i => rankOne ℂ (u i) (v i)) A)
    (hb : HasSum (fun i => rankOne ℂ (r i) (t i)) B)
    (S : E →L[ℂ] E) (x y : E) :
    HasSum (fun i : ι ⊕ κ =>
      ((Sum.elim (fun j => ‖u j‖ * ‖v j‖) (fun j => ‖r j‖ * ‖t j‖) i : ℝ) : ℂ) *
      (inner ℂ x (Sum.elim (fun j => direction (u j)) (fun j => S (direction (r j))) i) *
        inner ℂ (Sum.elim (fun j => direction (v j)) (fun j => direction (t j)) i) y))
      (inner ℂ x ((A + S.comp B) y)) := by
  rw [add_apply,inner_add_right]
  refine HasSum.sum (entry ha x y) ?_
  have h := entry hb (ContinuousLinearMap.adjoint S x) y
  simp_rw [ContinuousLinearMap.adjoint_inner_left] at h
  exact h

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem shift_bound (A : E →L[ℂ] E) (e : HilbertBasis β ℂ E) (s : Finset β)
    {x : E} (b : ‖x‖ ≤ 1) : ‖(1 + A.comp (projection e s)) x‖ ≤ 1 + ‖A‖ := by
  rw [add_apply,one_apply_eq_self,
    ContinuousLinearMap.comp_apply,projection_apply]
  exact (norm_add_le _ _).trans (add_le_add b ((A.le_of_opNorm_le le_rfl _).trans
    (mul_le_of_le_one_right (norm_nonneg _) ((Feature.proj_norm _ _ _).trans b))))

end Toda.Fred
