module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! Lowest breather at n=1. Here x=u/2, d=π/(4λ), μ=λu/π.
The assumptions list the nonzero trigonometric factors used in division. -/
@[expose] public section
noncomputable section
open Complex
open scoped Real
namespace Toda.Breather

def blockI (l μ a : ℂ) :=
  sin (π * (μ+a)/(2*l)) / sin (π * (μ-a)/(2*l))

def dg (l μ : ℂ) :=
  blockI l μ (-l/2) * blockI l μ (1/2-l) * blockI l μ (-l/2-1/2)

def ghoshal (x d : ℂ) :=
  cos (x+d) * cos (x-π/4-d) * sin (x+π/4) /
    (cos (x-d) * cos (x+π/4+d) * sin (x-π/4)) *
  ((cos (2*d) - sin (2*x)) / (cos (2*d) + sin (2*x))) *
  ((1 - sin (2*x)) / (1 + sin (2*x)))

theorem product_form (l μ : ℂ) (hl : l ≠ 0) :
    let x := π * μ/(2*l)
    let d := π/(4*l)
    dg l μ = -(sin (x-π/4) / sin (x+π/4)) * (cos (x+d) / cos (x-d)) *
      (sin (x-π/4-d) / sin (x+π/4+d)) := by
  intro x d
  unfold dg blockI
  rw [show (π:ℂ)*(μ+ -l/2)/(2*l) = x-π/4 by unfold x; field_simp; ring,
      show (π:ℂ)*(μ- -l/2)/(2*l) = x+π/4 by unfold x; field_simp; ring,
      show (π:ℂ)*(μ+(1/2-l))/(2*l) = x+d-π/2 by unfold x d; field_simp; ring,
      show (π:ℂ)*(μ-(1/2-l))/(2*l) = x-d+π/2 by unfold x d; field_simp; ring,
      show (π:ℂ)*(μ+(-l/2-1/2))/(2*l) = x-π/4-d by unfold x d; field_simp; ring,
      show (π:ℂ)*(μ-(-l/2-1/2))/(2*l) = x+π/4+d by unfold x d; field_simp; ring,
      sin_sub_pi_div_two, sin_add_pi_div_two]
  ring

private theorem split_minus (x d : ℂ) :
    cos (2*d) - sin (2*x) = -2*cos (x+π/4+d)*sin (x-π/4-d) := by
  rw [sub_eq_add_neg, ← cos_add_pi_div_two (2*x), add_comm (cos _), cos_add_cos,
    show (2*x+π/2+2*d)/2 = x+π/4+d by ring,
    show (2*x+π/2-2*d)/2 = x-π/4-d+π/2 by ring, cos_add_pi_div_two]
  ring

private theorem split_plus (x d : ℂ) :
    cos (2*d) + sin (2*x) = 2*cos (x-π/4-d)*sin (x+π/4+d) := by
  rw [← cos_sub_pi_div_two (2*x), add_comm (cos _), cos_add_cos,
    show (2*x-π/2+2*d)/2 = x+π/4+d-π/2 by ring,
    show (2*x-π/2-2*d)/2 = x-π/4-d by ring, cos_sub_pi_div_two]
  ring

theorem ratio_identity (x d : ℂ)
    (a : sin (x+π/4) ≠ 0) (b : sin (x-π/4) ≠ 0)
    (c : cos (x+π/4+d) ≠ 0) (e : cos (x-π/4-d) ≠ 0)
    (f : cos (x-d) ≠ 0) (g : sin (x+π/4+d) ≠ 0) :
    -(sin (x-π/4) / sin (x+π/4)) * (cos (x+d) / cos (x-d)) *
      (sin (x-π/4-d) / sin (x+π/4+d)) = ghoshal x d := by
  have minus : 1 - sin (2*x) = 2*sin (x-π/4)^2 := by
    rw [← cos_sub_pi_div_two (2*x), show 2*x-π/2 = 2*(x-π/4) by ring,
      cos_two_mul_eq_one_sub]
    ring
  have plus : 1 + sin (2*x) = 2*sin (x+π/4)^2 := by
    rw [show sin (2*x) = -cos (2*(x+π/4)) by
      rw [show 2*(x+π/4) = 2*x+π/2 by ring, cos_add_pi_div_two, neg_neg],
      cos_two_mul_eq_one_sub]
    ring
  rw [ghoshal, split_minus, split_plus, minus, plus]
  generalize sin (x+π/4) = A at *
  generalize sin (x-π/4) = B at *
  generalize cos (x+π/4+d) = C at *
  generalize cos (x-π/4-d) = E at *
  generalize cos (x-d) = F at *
  generalize sin (x+π/4+d) = G at *
  field_simp

/-- prp-breather-amplitude at η=π/2 and ϑ=0. -/
theorem lowest (l u : ℂ) (hl : l ≠ 0) :
    let x := u/2
    let d := π/(4*l)
    sin (x+π/4) ≠ 0 → sin (x-π/4) ≠ 0 →
    cos (x+π/4+d) ≠ 0 → cos (x-π/4-d) ≠ 0 →
    cos (x-d) ≠ 0 → sin (x+π/4+d) ≠ 0 →
    dg l (l*u/π) = ghoshal x d := by
  intro x d
  have hp : (π:ℂ) ≠ 0 := ofReal_ne_zero.mpr Real.pi_ne_zero
  have h := product_form l (l*u/π) hl
  dsimp only at h
  rw [show (π:ℂ) * (l*u/π)/(2*l) = x by unfold x; field_simp] at h
  rw [h]
  exact ratio_identity x d

end Toda.Breather
