module

public import TodaProof.Cauchy
public import Mathlib.LinearAlgebra.Matrix.Notation

/-! Two cyclic shifts are rank-one perturbations. The diagonal column
factor moves to the left by the determinant identity det(1+AB)=det(1+BA). -/
@[expose] public section
noncomputable section
namespace Toda.Cauchy
open Matrix

variable {N : Type*}

def columns (P Q u : N → ℂ) : Matrix N (Fin 2) ℂ :=
  Matrix.of fun i => ![u i * (P i - Q i), u i * (P i - Q i) / P i]

def rows (Q : N → ℂ) : Matrix (Fin 2) N ℂ :=
  Matrix.of ![fun _ => 1, fun i => (Q i)⁻¹]

theorem mapped [LinearOrder N] [Fintype N] (R : Type*) [CommRing R]
    (φ : ℂ →+* R) (P Q : N → ℂ) (u : N → R) (h : ∀ i j, P i - Q j ≠ 0) :
    (1 + diagonal u * (kernel P Q).map φ).det =
      ∑ S : Finset N, φ (∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k) * ∏ i ∈ S, u i := by
  rw [principal]
  refine Finset.sum_congr rfl fun S _ => ?_
  let A := ((kernel P Q).map φ).submatrix (Subtype.val : S → N) (Subtype.val : S → N)
  have eq : (diagonal u * (kernel P Q).map φ).submatrix (Subtype.val : S → N)
      (Subtype.val : S → N) = Matrix.of fun (i j : S) => u i * A i j := by
    refine Matrix.ext fun i j => ?_
    rw [submatrix_apply, diagonal_mul]
    rfl
  rw [eq, det_mul_column (fun i : S => u i) A, Finset.prod_coe_sort S u, mul_comm]
  unfold A
  rw [← φ.map_det_submatrix, minor P Q h]

variable [DecidableEq N] [Fintype N] (P Q u : N → ℂ)

def base := 1 + diagonal u * kernel P Q

theorem shift_add (hq : ∀ i, Q i ≠ 0) (h : ∀ i j, P i - Q j ≠ 0) :
    (base P Q u + columns P Q u * ((!![0,1;0,0] : Matrix (Fin 2) (Fin 2) ℂ) * rows Q)).det =
      (base P Q (fun i => u i * (P i / Q i))).det := by
  let v := fun i => u i * P i
  let w := fun i => (Q i)⁻¹
  have eq : diagonal u * kernel P Q + columns P Q u * ((!![0,1;0,0] : Matrix (Fin 2) (Fin 2) ℂ) * rows Q) =
      diagonal v * kernel P Q * diagonal w := by
    refine Matrix.ext fun i j => ?_
    rw [Matrix.add_apply, diagonal_mul, mul_diagonal, diagonal_mul]
    simp [columns, rows, Matrix.mul_apply, Fin.sum_univ_two, kernel, v, w]
    field_simp [hq, h]
    ring
  have wt : (fun i => w i * v i) = (fun i => u i * (P i / Q i)) := by
    funext i
    unfold w v
    rw [div_eq_mul_inv]
    ring
  unfold base
  rw [add_assoc, eq, det_one_add_mul_comm, ← Matrix.mul_assoc, diagonal_mul_diagonal, wt]

theorem shift_sub (hp : ∀ i, P i ≠ 0) (h : ∀ i j, P i - Q j ≠ 0) :
    (base P Q u + columns P Q u * ((!![0,0;-1,0] : Matrix (Fin 2) (Fin 2) ℂ) * rows Q)).det =
      (base P Q (fun i => u i * (Q i / P i))).det := by
  let v := fun i => u i / P i
  have eq : diagonal u * kernel P Q + columns P Q u * ((!![0,0;-1,0] : Matrix (Fin 2) (Fin 2) ℂ) * rows Q) =
      diagonal v * kernel P Q * diagonal Q := by
    refine Matrix.ext fun i j => ?_
    rw [Matrix.add_apply, diagonal_mul, mul_diagonal, diagonal_mul]
    simp [columns, rows, Matrix.mul_apply, Fin.sum_univ_two, kernel, v]
    field_simp [hp, h]
    ring
  have wt : (fun i => Q i * v i) = (fun i => u i * (Q i / P i)) := by
    funext i
    unfold v
    ring
  unfold base
  rw [add_assoc, eq, det_one_add_mul_comm, ← Matrix.mul_assoc, diagonal_mul_diagonal, wt]

end Toda.Cauchy
