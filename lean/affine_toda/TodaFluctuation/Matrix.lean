module

public import TodaFluctuation.Linearize

/-! Reconstruct the fluctuation operator in the ambient cyclic coordinates.
The simple root αⱼ is eⱼ - eⱼ₊₁. -/
@[expose] public section
noncomputable section
namespace Toda.Probe
open Toda.Domain
variable {h : ℕ} [NeZero h]

def root (j i : ZMod h) : ℂ := (if j = i then 1 else 0) - (if j = i-1 then 1 else 0)

def V (m : ℂ) (T : Profile h) (x : ℝ) (i l : ZMod h) :=
  ∑ j, weight m T j x * root j i * root j l

theorem symmetric (m : ℂ) (T : Profile h) (x : ℝ) (i l : ZMod h) :
    V m T x i l = V m T x l i := Finset.sum_congr rfl fun _ _ => by ring

def reconstruct (v : Profile h) : Profile h := fun i => v i - v (i-1)

private theorem contract (j : ZMod h) (f : ZMod h → ℂ) :
    ∑ l, root j l * f l = f j - f (j+1) := by
  simp [root, sub_mul, Finset.sum_sub_distrib, eq_sub_iff_add_eq]

theorem apply_matrix (m : ℂ) (T v : Profile h) (i : ZMod h) (x : ℝ) :
    applyV (V m T) (reconstruct v) i x =
      let r := fun j => weight m T j x * (2 * v j x - v (j-1) x - v (j+1) x)
      r i - r (i-1) := by
  unfold applyV V
  simp only [Finset.sum_mul, mul_assoc]
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum, contract]
  simp [root, reconstruct, sub_mul, mul_sub, Finset.sum_sub_distrib]
  ring

theorem lift_equation {m z : ℂ} {T v u : Profile h}
    (sm : ∀ j, Smooth (v j))
    (eqn : ∀ j x, deriv (deriv (v j)) x + z * v j x + u j x =
      weight m T j x * (2 * v j x - v (j-1) x - v (j+1) x)) :
    op (V m T) z (reconstruct v) = reconstruct u := by
  funext i x
  have d : deriv (v i - v (i-1)) = deriv (v i) - deriv (v (i-1)) :=
    funext fun y => deriv_sub ((sm i).1 y) ((sm _).1 y)
  rw [op, apply_matrix]
  simp only [reconstruct, Pi.sub_apply, d, deriv_sub ((sm i).2 x) ((sm (i-1)).2 x)]
  linear_combination eqn (i-1) x - eqn i x

theorem homogeneous {m z : ℂ} {T v : Profile h}
    (input : modeEq m z T v ∧ ∀ j, Smooth (v j)) :
    op (V m T) z (reconstruct v) = 0 := by
  have eqn := lift_equation (u := 0) (m := m) (T := T) (z := z) input.2
    (fun j x => by simpa using input.1 j x)
  rw [eqn]
  funext i x
  simp [reconstruct]

end Toda.Probe
