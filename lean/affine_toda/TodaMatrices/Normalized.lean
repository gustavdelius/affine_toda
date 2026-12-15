module

public import TodaMatrices.Crossing

/-! Crossing signs and a scalar choice at the reflectionless coupling λ=2.
The checks below use no integral representation of S₀. -/
@[expose] public section
noncomputable section
open Complex Toda.Six
open scoped Real
namespace Toda.Crossing

/-- Graded conjugation by the antisymmetric two-state matrix on the first leg. -/
def graded (M : Matrix Pair Pair ℂ) : Matrix Pair Pair ℂ :=
  Matrix.of fun i j => if i.1 = j.1 then cross M i j else -cross M i j

def other (α x a : ℂ) :=
  S a (-(a * (sinh x / sinh (α-x)))) (a * (sinh α / sinh (α-x)))

theorem other_matrix (α x a : ℂ) :
    other α x a = a • principal (exp α) (exp x) := by
  have e : principal (-exp α) (exp x) =
      S 1 (sinh x / sinh (α-x)) (sinh α / sinh (α-x)) := principal_sinh α x
  rw [principal_form _ _ (exp_ne_zero _), neg_sq, neg_mul, neg_div] at e
  have t := congrArg (fun M : Matrix Pair Pair ℂ => M (false,true) (false,true)) e
  have r := congrArg (fun M : Matrix Pair Pair ℂ => M (false,true) (true,false)) e
  simp only [S, Matrix.of_apply, weight] at t r
  rw [other, principal_form _ _ (exp_ne_zero _), ← t, ← r, mul_neg, neg_neg]
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;> simp [S, weight]

theorem opposite_crossing (α x a : ℂ) (hx : sinh x ≠ 0) (hd : sinh (α-x) ≠ 0) :
    other α (α-x) (a * (sinh x / sinh (α-x))) = -graded (other α x a) := by
  have ht : a * (sinh x / sinh (α-x)) * (sinh (α-x) / sinh x) = a := by field_simp
  have hr : a * (sinh x / sinh (α-x)) * (sinh α / sinh x) = a*(sinh α / sinh (α-x)) := by
    field_simp
  rw [other, other, sub_sub_cancel, ht, hr]
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;> simp [graded, S, weight, cross]

def scalarTwo (θ : ℂ) :=
  sinh (θ/2+π*I/4) / sinh (θ/2-π*I/4)

def fullTwo (θ : ℂ) := S (scalarTwo θ) (-scalarTwo θ) 0

theorem scalar_origin : scalarTwo 0 = -1 := by
  have e : sinh (π*I/4) ≠ 0 := by
    intro h
    have f := sinh_two_mul (π*I/4)
    rw [h, mul_zero, zero_mul, show (2:ℂ)*(π*I/4) = (π/2 : ℂ)*I by ring,
      sinh_mul_I, sin_pi_div_two, one_mul] at f
    exact I_ne_zero f
  rw [scalarTwo, zero_div, zero_add, zero_sub, sinh_neg, div_neg, div_self e]

theorem scalar_cross (θ : ℂ) : scalarTwo (π*I-θ) = -scalarTwo θ := by
  rw [scalarTwo, scalarTwo, show (π*I-θ)/2+π*I/4 = -(θ/2+π*I/4)+π*I by ring,
    show (π*I-θ)/2-π*I/4 = -(θ/2-π*I/4) by ring, sinh_add_pi_mul_I,
    sinh_neg, neg_neg, sinh_neg, div_neg]

theorem two_crossing (θ : ℂ) : fullTwo (π*I-θ) = cross (fullTwo θ) := by
  rw [fullTwo, fullTwo, exchange, scalar_cross, neg_neg]

theorem two_unitary (θ : ℂ) (hp : sinh (θ/2+π*I/4) ≠ 0)
    (hm : sinh (θ/2-π*I/4) ≠ 0) : fullTwo θ * fullTwo (-θ) = 1 := by
  have e : scalarTwo θ * scalarTwo (-θ) = 1 := by
    rw [scalarTwo, scalarTwo, show -θ/2+π*I/4 = -(θ/2-π*I/4) by ring,
      show -θ/2-π*I/4 = -(θ/2+π*I/4) by ring, sinh_neg, sinh_neg,
      neg_div_neg_eq, div_mul_div_cancel₀ hm, div_self hp]
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;>
    simp [fullTwo, S, weight, Matrix.mul_apply, Fintype.sum_prod_type,
      e]

theorem two_normalization (θ : ℂ) (h : sinh (2*θ) ≠ 0) :
    normalized (2*π*I) (2*θ) (scalarTwo θ) = fullTwo θ := by
  have a : sinh (2*π*I) = 0 := by
    rw [show (2:ℂ)*π*I = (0+π*I)+π*I by ring, sinh_add_pi_mul_I, sinh_add_pi_mul_I,
      sinh_zero, neg_zero, neg_zero]
  have b : sinh (2*π*I - 2*θ) = -sinh (2*θ) := by
    rw [show 2*π*I-2*θ = (-(2*θ)+π*I)+π*I by ring,
      sinh_add_pi_mul_I, sinh_add_pi_mul_I, neg_neg, sinh_neg]
  rw [normalized, fullTwo, a, b, div_neg, div_self h, mul_neg_one, zero_div, mul_zero]

end Toda.Crossing
