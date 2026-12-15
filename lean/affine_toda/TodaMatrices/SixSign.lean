module

public import TodaMatrices.SixUnitary
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Tactic.LinearCombination

@[expose] public section
noncomputable section
namespace Toda.Six

variable {q z : ℂ}

theorem flip_tensor (A : Matrix Bool Bool ℂ) : flip * tensor A A = tensor A A * flip := by
  apply Matrix.ext
  intro i j
  rw [flip_left, flip_right]
  exact mul_comm _ _

theorem trace_R (q z : ℂ) : (R q z).trace = 2 + 2 * (q*(1-z)/(q^2-z)) := by
  simp [Matrix.trace, Matrix.diag, Fintype.sum_prod_type, R_apply,
    checkR, weight]
  ring

/-- The unbraided trace rules out *every* simultaneous basis change on the two factors. -/
theorem no_common_basis (hq : q ≠ 0) (hz : z ≠ 1) (hd : q^2 ≠ z)
    (A : Matrix Bool Bool ℂ) (B : Matrix Pair Pair ℂ) (hB : B * tensor A A = 1) :
    checkR (-q) z ≠ tensor A A * checkR q z * B := by
  intro eq
  have e : (R (-q) z).trace = (R q z).trace := by
    unfold R
    rw [eq, ← Matrix.mul_assoc flip _ B, ← Matrix.mul_assoc flip, flip_tensor,
      Matrix.mul_assoc (tensor A A), Matrix.trace_mul_comm, ← Matrix.mul_assoc,
      hB, Matrix.one_mul]
  rw [trace_R, trace_R, neg_sq, neg_mul, neg_div] at e
  apply div_ne_zero (mul_ne_zero hq (sub_ne_zero.mpr hz.symm)) (sub_ne_zero.mpr hd)
  linear_combination -e / 4

def triplet (q a b d : ℂ) : Pair → ℂ
  | (false,false) => a
  | (false,true) => b
  | (true,false) => q*b
  | (true,true) => d

def singlet (q : ℂ) : Pair → ℂ
  | (false,true) => q
  | (true,false) => -1
  | _ => 0

def rho (q z : ℂ) := (1-q^2*z)/(z-q^2)

open Matrix

theorem triplet_eigen (hd : q^2 ≠ z) (a b d : ℂ) :
    checkR q z *ᵥ triplet q a b d = triplet q a b d := by
  have e := sub_ne_zero.mpr hd
  funext x
  obtain ⟨i,j⟩ := x
  cases i <;> cases j <;>
    simp [mulVec, dotProduct, checkR, weight, triplet, Fintype.sum_prod_type]
  all_goals field_simp
  all_goals ring

theorem singlet_eigen (hd : q^2 ≠ z) :
    checkR q z *ᵥ singlet q = rho q z • singlet q := by
  have e := sub_ne_zero.mpr hd
  have f := sub_ne_zero.mpr hd.symm
  funext x
  obtain ⟨i,j⟩ := x
  cases i <;> cases j <;>
    simp [mulVec, dotProduct, checkR, weight, singlet, rho, Fintype.sum_prod_type]
  all_goals field_simp
  all_goals ring

end Toda.Six
