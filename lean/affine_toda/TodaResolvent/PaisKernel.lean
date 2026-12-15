module

public import TodaFluctuation.JostTriangular
public import Mathlib.LinearAlgebra.Matrix.SchurComplement
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! Exact semiseparable elimination on an arbitrary mesh. The site index may
include an internal coordinate, so repeated positions are essential. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Complex

variable {I C : Type*} [Fintype C] (κ : C → ℂ) (x : I → ℝ) (P : Matrix I C ℂ)
    (Q : Matrix C I ℂ)

def green (k : ℂ) (s t : ℝ) := exp (-k * |s-t|) / (2*k)
def kernel : Matrix I I ℂ :=
  Matrix.of fun i j => ∑ c, P i c * green (κ c) (x i) (x j) * Q c j

def incoming : Matrix I C ℂ := Matrix.of fun i c => P i c * exp (κ c * x i)
def outgoing : Matrix C I ℂ :=
  Matrix.of fun c i => exp (-κ c * x i) / (2*κ c) * Q c i

def lower : Matrix I I ℂ := kernel κ x P Q - incoming κ x P * outgoing κ x Q

theorem split_green (k : ℂ) (s t : ℝ) (h : s ≤ t) :
    green k s t = exp (k*s) * (exp (-k*t) / (2*k)) := by
  rw [green, abs_of_nonpos (sub_nonpos.mpr h), ofReal_neg, ofReal_sub, ← mul_div_assoc, ← exp_add]
  congr 2
  ring

theorem strict (i j : I) (h : x i ≤ x j) : lower κ x P Q i j = 0 := by
  rw [lower, Matrix.sub_apply, sub_eq_zero, kernel, of_apply, Matrix.mul_apply]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [incoming, outgoing, of_apply, of_apply, split_green _ _ _ h]
  ring

variable [DecidableEq I]

theorem unit_lower : Toda.Jost.UnitTri (fun i => (x i : ℂ)) (1 + lower κ x P Q) := by
  constructor
  · intro i
    simp [strict κ x P Q i i le_rfl]
  · intro i j h ne
    by_contra! hr
    exact ne (by simp [h, strict κ x P Q i j hr])

variable [Fintype I]

theorem volterra_det : (1 + lower κ x P Q).det = 1 :=
  Toda.Jost.det_triangular (unit_lower κ x P Q)

def solve : Matrix I C ℂ := (1 + lower κ x P Q)⁻¹ * incoming κ x P

theorem solve_eq : (1 + lower κ x P Q) * solve κ x P Q = incoming κ x P := by
  rw [solve, ← Matrix.mul_assoc, Matrix.mul_nonsing_inv _ (by rw [volterra_det]; exact isUnit_one),
    Matrix.one_mul]

theorem solve_unique {Y : Matrix I C ℂ}
    (h : (1 + lower κ x P Q) * Y = incoming κ x P) : solve κ x P Q = Y := by
  rw [solve, ← h, ← Matrix.mul_assoc, Matrix.nonsing_inv_mul _ (by
    rw [volterra_det]; exact isUnit_one), Matrix.one_mul]

variable [DecidableEq C]

def transmission : Matrix C C ℂ := 1 + outgoing κ x Q * solve κ x P Q

theorem mesh_det : (1 + kernel κ x P Q).det = (transmission κ x P Q).det := by
  have idn : 1 + kernel κ x P Q =
      (1 + lower κ x P Q) * (1 + solve κ x P Q * outgoing κ x Q) := by
    rw [Matrix.mul_add, Matrix.mul_one, ← Matrix.mul_assoc, solve_eq, add_assoc, lower,
      sub_add_cancel]
  rw [idn, Matrix.det_mul, volterra_det, one_mul, det_one_add_mul_comm, transmission]

end Toda.Pais
