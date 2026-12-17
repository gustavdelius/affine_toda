module

public import TodaMatrices.Six
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Tactic.LinearCombination

/-! The four-by-four sine-Gordon S matrix, in the unbraided convention. -/
@[expose] public section
noncomputable section
open Complex Toda.Six
open scoped Real
namespace Toda.Crossing

def qPhysical (β : ℂ) := exp (-4*π^2*I/β^2)

theorem physical_sign (β : ℂ) :
    qPhysical β = -exp (-π*I*(4*π/β^2-1)) := by
  rw [show -((π:ℂ))*I*(4*π/β^2-1) = -4*π^2*I/β^2 + π*I by ring,
    exp_add, exp_pi_mul_I, mul_neg_one, neg_neg]
  rfl

def S (a t r : ℂ) : Matrix Pair Pair ℂ := Matrix.of (weight a t r t)

/-- Conjugation by σₓ on leg one after partial transpose of S₂₁. -/
def cross (M : Matrix Pair Pair ℂ) : Matrix Pair Pair ℂ :=
  Matrix.of fun i j => M (i.2, !j.1) (j.2, !i.1)

theorem exchange (a t r : ℂ) : cross (S a t r) = S t a r := by
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;> rfl

/-- Principal gradation removes the two opposite powers of y. -/
def principal (Q y : ℂ) : Matrix Pair Pair ℂ :=
  Matrix.of fun i j => (if j.1 then y else 1) / (if i.1 then y else 1) *
    R Q (y^2) i j

theorem principal_form (Q y : ℂ) (hy : y ≠ 0) :
    principal Q y = S 1 (Q*(1-y^2)/(Q^2-y^2)) (y*(Q^2-1)/(Q^2-y^2)) := by
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;>
    simp [principal, R_apply, checkR, S, weight, div_self hy]
  all_goals simp only [div_eq_mul_inv, sq, ← mul_assoc, inv_mul_cancel_left₀ hy]

/-- α=iπλ and x=λθ, hence Q=q⁻¹=−exp α. -/
theorem principal_sinh (α x : ℂ) :
    principal (-exp α) (exp x) =
      S 1 (sinh x / sinh (α-x)) (sinh α / sinh (α-x)) := by
  have den : 2 * exp α * exp x * sinh (α-x) = (-exp α)^2 - exp x^2 := by
    rw [sinh, exp_sub, neg_sub, exp_sub]
    field_simp
  have num (z : ℂ) : 2 * exp z * sinh z = exp z^2-1 := by
    rw [sinh, exp_neg]
    field_simp
  have nn : 2 * exp α * exp x ≠ 0 :=
    mul_ne_zero (mul_ne_zero (by norm_num) (exp_ne_zero _)) (exp_ne_zero _)
  rw [principal_form _ _ (exp_ne_zero _), ← den,
    show -exp α*(1-exp x^2) = 2*exp α*exp x*sinh x by
      linear_combination exp α * (num x).symm,
    show exp x*((-exp α)^2-1) = 2*exp α*exp x*sinh α by
      linear_combination exp x * (num α).symm,
    mul_div_mul_left _ _ nn, mul_div_mul_left _ _ nn]

def normalized (α x a : ℂ) :=
  S a (a * (sinh x / sinh (α-x))) (a * (sinh α / sinh (α-x)))

theorem normalized_matrix (α x a : ℂ) :
    normalized α x a = a • principal (-exp α) (exp x) := by
  rw [principal_sinh]
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;>
    simp [normalized, S, weight]

/-- The scalar equation required for crossing at a regular point. -/
theorem physical_crossing (α x a : ℂ) (hx : sinh x ≠ 0) (hd : sinh (α-x) ≠ 0) :
    normalized α (α-x) (a * (sinh x / sinh (α-x))) = cross (normalized α x a) := by
  rw [normalized, normalized, exchange, sub_sub_cancel]
  congr 1 <;> field_simp

theorem physical_unitarity (α x a b : ℂ) (hab : a*b = 1)
    (hm : sinh (α-x) ≠ 0) (hp : sinh (α+x) ≠ 0) :
    normalized α x a * normalized α (-x) b = 1 := by
  have e : sinh (α-x)*sinh (α+x) = sinh α^2 - sinh x^2 := by
    rw [sinh_sub, sinh_add, mul_comm (cosh α) (sinh x)]
    linear_combination sinh α^2 * cosh_sq_sub_sinh_sq x - sinh x^2 * cosh_sq_sub_sinh_sq α
  have diag : (a*(sinh x/sinh (α-x)))*(b*(-sinh x/sinh (α+x))) +
      (a*(sinh α/sinh (α-x)))*(b*(sinh α/sinh (α+x))) = 1 := by
    field_simp
    linear_combination (sinh α^2 - sinh x^2)*hab - e
  have off : (a*(sinh x/sinh (α-x)))*(b*(sinh α/sinh (α+x))) +
      (a*(sinh α/sinh (α-x)))*(b*(-sinh x/sinh (α+x))) = 0 := by ring
  apply Matrix.ext
  rintro ⟨i,j⟩ ⟨k,l⟩
  cases i <;> cases j <;> cases k <;> cases l <;>
    simp [normalized, S, Matrix.mul_apply, weight,
      Fintype.sum_prod_type, hab, sub_neg_eq_add, sinh_neg]
  all_goals first | exact diag | exact off | rw [add_comm]; exact diag | rw [add_comm]; exact off

end Toda.Crossing
