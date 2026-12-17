module

public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.Analysis.Complex.Trigonometric
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

@[expose] public section
noncomputable section
namespace Toda.Six

abbrev Pair := Bool × Bool

/-- The ordered basis is 00, 01, 10, 11. -/
def weight (a c b d : ℂ) : Pair → Pair → ℂ
  | (false,false), (false,false) => a
  | (true,true), (true,true) => a
  | (false,true), (false,true) => c
  | (true,false), (true,false) => d
  | (false,true), (true,false) => b
  | (true,false), (false,true) => b
  | _, _ => 0

/-- Homogeneous gradation, Chapter 7 coproduct. -/
def checkR (q z : ℂ) : Matrix Pair Pair ℂ :=
  Matrix.of (weight 1 (z*(q^2-1)/(q^2-z)) (q*(1-z)/(q^2-z)) ((q^2-1)/(q^2-z)))

def flip : Matrix Pair Pair ℂ := Matrix.of fun i j => if i = j.swap then 1 else 0

def R (q z : ℂ) := flip * checkR q z

theorem flip_left (M : Matrix Pair Pair ℂ) (i j : Pair) : (flip * M) i j = M i.swap j := by
  have e (x : Pair) : i = x.swap ↔ x = i.swap := by
    rw [eq_comm, Prod.swap_eq_iff_eq_swap]
  simp [Matrix.mul_apply, flip, e, ite_mul]

theorem flip_right (M : Matrix Pair Pair ℂ) (i j : Pair) : (M * flip) i j = M i j.swap := by
  simp [Matrix.mul_apply, flip, mul_ite]

theorem R_apply (q z : ℂ) (i j : Pair) : R q z i j = checkR q z i.swap j :=
  flip_left _ _ _

theorem flip_sq : flip * flip = 1 := by
  apply Matrix.ext
  intro i j
  rw [flip_right, Matrix.one_apply]
  simp [flip]

end Toda.Six
