module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Data.Finset.Max
public import Mathlib.Logic.Equiv.Option
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! Eliminate the least index. Since the pivot is one, the Schur complement
is a row and column rescaling of the same normalized Cauchy matrix. -/
@[expose] public section
noncomputable section
namespace Toda.Cauchy
open Matrix

variable {N : Type*} (P Q : N → ℂ)

def kernel : Matrix N N ℂ := Matrix.of fun i j => (P i - Q i) / (P i - Q j)

def pair (i k : N) := ((P i - P k) * (Q k - Q i)) / ((P i - Q k) * (P k - Q i))

private theorem pivot (h : ∀ i j, P i - Q j ≠ 0) (a i j : N) :
    kernel P Q i j - kernel P Q i a * kernel P Q a j =
    (P a - P i) / (P i - Q a) * ((Q j - Q a) / (P a - Q j) * kernel P Q i j) := by
  simp only [kernel, of_apply]
  field_simp [h]
  ring

private theorem insert_det [DecidableEq N] (h : ∀ i j, P i - Q j ≠ 0)
    (a : N) (S : Finset N) (ha : a ∉ S) :
    ((kernel P Q).submatrix (Subtype.val : ↥(insert a S) → N) (Subtype.val : ↥(insert a S) → N)).det =
    (∏ i ∈ S, pair P Q a i) *
      ((kernel P Q).submatrix (Subtype.val : S → N) (Subtype.val : S → N)).det := by
  let e : (↥S ⊕ Unit) ≃ ↥(insert a S) :=
    (Equiv.optionEquivSumPUnit S).symm.trans (Finset.subtypeInsertEquivOption ha).symm
  let A := (kernel P Q).submatrix (Subtype.val : S → N) (Subtype.val : S → N)
  let B : Matrix S Unit ℂ := Matrix.of fun i _ => kernel P Q i a
  let C : Matrix Unit S ℂ := Matrix.of fun _ j => kernel P Q a j
  let D := (kernel P Q).submatrix (Subtype.val : ↥(insert a S) → N)
    (Subtype.val : ↥(insert a S) → N)
  have block : D.submatrix e e = fromBlocks A B C 1 := by
    ext (i | i) (j | j)
    · rfl
    · rfl
    · rfl
    · change (P a - Q a) / (P a - Q a) = (1 : Matrix Unit Unit ℂ) i j
      rw [div_self (h a a), Subsingleton.elim i j, Matrix.one_apply_eq]
  let r (i : S) := (P a - P i) / (P i - Q a)
  let t (i : S) := (Q i - Q a) / (P a - Q i)
  have schur : A - B * C = Matrix.of fun i j =>
      r i * (Matrix.of fun k l => t l * A k l) i j := by
    ext i j
    rw [Matrix.sub_apply, Matrix.mul_apply, Fintype.sum_unique]
    exact pivot P Q h a i j
  rw [← det_submatrix_equiv_self e D, block, det_fromBlocks_one₂₂, schur,
    det_mul_column, det_mul_row, ← mul_assoc, ← Finset.prod_mul_distrib]
  have eq : ∏ i, r i * t i = ∏ i ∈ S, pair P Q a i := by
    rw [← Finset.prod_coe_sort S (pair P Q a)]
    refine Finset.prod_congr rfl fun i _ => ?_
    unfold r t pair
    rw [div_mul_div_comm, mul_comm (P i - Q a)]
  rw [eq]

variable [LinearOrder N]

theorem minor (h : ∀ i j, P i - Q j ≠ 0) (S : Finset N) :
    ((kernel P Q).submatrix (Subtype.val : S → N) (Subtype.val : S → N)).det =
      ∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k := by
  induction S using Finset.induction_on_min with
  | empty => simp
  | insert a S ha ih =>
    have na : a ∉ S := fun u => lt_irrefl a (ha a u)
    rw [insert_det P Q h a S na, ih, Finset.prod_insert na,
      Finset.filter_insert, ite_eq_right (lt_irrefl a), Finset.filter_eq_self.mpr ha]
    congr 1
    refine Finset.prod_congr rfl fun i hi => ?_
    rw [Finset.filter_insert, ite_eq_right (not_lt_of_ge (ha i hi).le)]

omit [LinearOrder N] in
theorem principal {R : Type*} [CommRing R] [DecidableEq N] [Fintype N] (M : Matrix N N R) :
    (1 + M).det = ∑ S : Finset N,
      (M.submatrix (Subtype.val : S → N) (Subtype.val : S → N)).det := by
  rw [add_comm]
  change detRowAlternating (M.row + (1 : Matrix N N R).row) = _
  rw [AlternatingMap.map_add_univ]
  exact Finset.sum_congr rfl fun S _ => det_piecewise_one_eq_submatrix_det M S

theorem expansion [Fintype N] (h : ∀ i j, P i - Q j ≠ 0) (u : N → ℂ) :
    (1 + Matrix.diagonal u * kernel P Q).det =
      ∑ S : Finset N, (∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k) * ∏ i ∈ S, u i := by
  rw [principal]
  refine Finset.sum_congr rfl fun S _ => ?_
  let A := (kernel P Q).submatrix (Subtype.val : S → N) (Subtype.val : S → N)
  have eq : (Matrix.diagonal u * kernel P Q).submatrix (Subtype.val : S → N)
      (Subtype.val : S → N) = Matrix.of fun (i j : S) => u i * A i j := by
    ext i j
    rw [submatrix_apply, diagonal_mul]
    rfl
  rw [eq, det_mul_column (fun i : S => u i) A, Finset.prod_coe_sort S u, mul_comm]
  exact congrArg (· * ∏ i ∈ S, u i) (minor P Q h S)

end Toda.Cauchy
