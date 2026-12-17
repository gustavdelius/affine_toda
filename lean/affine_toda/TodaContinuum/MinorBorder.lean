module

public import TodaContinuum.MinorTuple
public import Mathlib.LinearAlgebra.Matrix.SchurComplement

/-! Rank-one determinant formula for the sampled resolvent at two
arbitrary arguments, which need not belong to the grid. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Matrix
variable {α : Type*} {n : ℕ}
  (K : α → α → ℂ) (s : Fin n → α) (w : Fin n → ℝ)

def matrix := 1 + weighted (Matrix.of fun i j => K (s i) (s j)) w

def border (x y : α) : α → α → ℂ := fun u v => K u v + K u y * K x v

def ratio (x y : α) :=
  1 + K x y - (matrix (border K x y) s w).det / (matrix K s w).det

theorem update (x y : α) :
    matrix (border K x y) s w = matrix K s w +
      replicateCol Unit (fun i => K (s i) y) * replicateRow Unit (fun j => K x (s j) * w j) := by
  ext i j
  simp [matrix,weighted,border,Matrix.mul_apply]
  ring

theorem quotient (h : (matrix K s w).det ≠ 0) (x y : α) :
    ratio K s w x y = K x y -
      ∑ i, (K x (s i) * w i) * ((matrix K s w)⁻¹ *ᵥ fun j => K (s j) y) i := by
  rw [ratio,update,Matrix.det_add_replicateCol_mul_replicateRow (isUnit_iff_ne_zero.mpr h),
    mul_div_cancel_left₀ _ h,Matrix.det_unique,Matrix.mul_assoc]
  simp only [Matrix.add_apply,Matrix.one_apply_eq,Matrix.mul_apply,replicateCol_apply,
    replicateRow_apply,mulVec,dotProduct]
  ring

theorem sites (h : (matrix K s w).det ≠ 0) (y : α) (i : Fin n) :
    ratio K s w (s i) y = ((matrix K s w)⁻¹ *ᵥ fun j => K (s j) y) i := by
  let v := fun j => K (s j) y
  let u := (matrix K s w)⁻¹ *ᵥ v
  have e : matrix K s w *ᵥ u = v := by
    unfold u
    rw [mulVec_mulVec, mul_nonsing_inv _ (isUnit_iff_ne_zero.mpr h),
      one_mulVec]
  change (1 + weighted _ w) *ᵥ u = v at e
  rw [add_mulVec,one_mulVec] at e
  rw [quotient K s w h]
  exact sub_eq_iff_eq_add.mpr (congrFun e i).symm

theorem finite_eq (h : (matrix K s w).det ≠ 0) (x y : α) :
    ratio K s w x y + ∑ i, (K x (s i) * w i) * ratio K s w (s i) y = K x y := by
  simp_rw [sites K s w h y]
  rw [quotient K s w h,sub_add_cancel]

end Toda.Minor
