module

public import TodaProof.Mixed
public import Mathlib.LinearAlgebra.Matrix.Notation

/-! A rank-two determinant update and the two rank-one shifts. -/
@[expose] public section
noncomputable section
namespace Toda.Mixed
open Matrix

abbrev Two (R : Type*) := Matrix (Fin 2) (Fin 2) R

def stepP : Two ℂ := !![0,1;0,0]
def stepQ : Two ℂ := !![0,0;-1,0]
def flow : Two D := !![J 0 1 0 0,J 0 0 0 (-1);J 0 0 0 1,J 0 0 (-1) 0]

variable {N : Type*} [Fintype N] [DecidableEq N]
  (A : Matrix N N ℂ) (U : Matrix N (Fin 2) ℂ) (V : Matrix (Fin 2) N ℂ)

theorem reduce {R : Type*} [CommRing R] (φ : ℂ →+* R) (X : Two R) (h : A.det ≠ 0) :
    (A.map φ + U.map φ * (X * V.map φ)).det =
      φ A.det * (1 + X * (V * A⁻¹ * U).map φ).det := by
  have unit := isUnit_iff_ne_zero.mpr h
  have he : (A.map φ).det = φ A.det := (φ.map_det A).symm
  have inv : (A.map φ)⁻¹ = (A⁻¹).map φ := by
    apply Matrix.inv_eq_left_inv
    rw [← Matrix.map_mul, Matrix.nonsing_inv_mul _ unit, Matrix.map_one _ (map_zero φ) (map_one φ)]
  rw [Matrix.det_add_mul _ _ (he.symm ▸ unit.map φ : IsUnit (A.map φ).det), he, inv]
  simp only [Matrix.map_mul, Matrix.mul_assoc]

private theorem shift (Y : Two ℂ) (h : A.det ≠ 0) :
    (A + U * (Y * V)).det = A.det * (1 + Y * (V * A⁻¹ * U)).det := by
  rw [Matrix.det_add_mul _ _ (isUnit_iff_ne_zero.mpr h)]
  simp only [Matrix.mul_assoc]

private theorem shift_values (B : Two ℂ) :
    (1 + stepP * B).det = 1 + B 1 0 ∧ (1 + stepQ * B).det = 1 - B 0 1 := by
  simp only [Matrix.det_fin_two, Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two]
  simp [stepP, stepQ, sub_eq_add_neg]

private theorem flow_value (B : Two ℂ) :
    (1 + flow * B.map embed).det =
      J 1 (B 0 0) (-(B 1 1)) (B 0 1 - B 1 0 - B 0 0 * B 1 1 + B 0 1 * B 1 0) := by
  simp only [Matrix.det_fin_two, Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two]
  simp [flow, embed_eq, one_eq, times, plus, minus, eq_iff]
  ring

theorem two_by_two (h : A.det ≠ 0) {a b c d : ℂ}
    (e : (A.map embed + U.map embed * (flow * V.map embed)).det = J a b c d) :
    a*d-b*c = a^2 - (A + U * (stepQ * V)).det * (A + U * (stepP * V)).det := by
  rw [reduce _ _ _ _ _ h, flow_value, embed_eq, times, eq_iff] at e
  obtain ⟨rfl,rfl,rfl,rfl⟩ := e
  rw [shift A U V stepQ h, shift A U V stepP h,
    (shift_values _).2, (shift_values _).1]
  ring

end Toda.Mixed
