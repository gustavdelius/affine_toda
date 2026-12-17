module

public import TodaSpectral.Krein
public import Mathlib.LinearAlgebra.Matrix.DotProduct

/-! The finite-dimensional form and its adjoint in eq-krein-form. -/
@[expose] public section
noncomputable section
open Matrix
open scoped Matrix ComplexConjugate ComplexOrder
namespace Toda.Krein

variable {n : Type*} [Fintype n] {J : Matrix n n ℂ}

theorem hermitian (hj : J.IsHermitian) (x y : n → ℂ) :
    form J x y = conj (form J y x) := by
  change form J x y = star (form J y x)
  unfold form
  rw [Matrix.star_dotProduct, Matrix.star_mulVec, hj.eq, ← dotProduct_mulVec]

theorem positive {x : n → ℂ} (hx : x ≠ 0) (he : J *ᵥ x = x) : 0 < form J x x := by
  rw [form, he]
  exact dotProduct_star_self_pos_iff.mpr hx

theorem negative {x : n → ℂ} (hx : x ≠ 0) (he : J *ᵥ x = -x) : form J x x < 0 := by
  rw [form, he, dotProduct_neg, neg_lt_zero]
  exact dotProduct_star_self_pos_iff.mpr hx

def sharp (J A : Matrix n n ℂ) : Matrix n n ℂ := J * Aᴴ * J

variable [DecidableEq n]

theorem nondegenerate (hj : J * J = 1) {x : n → ℂ}
    (h : ∀ y, form J x y = 0) : x = 0 := by
  have e := h (J *ᵥ x)
  rw [form, mulVec_mulVec, hj, one_mulVec] at e
  exact dotProduct_star_self_eq_zero.mp e

theorem sharp_form (hj : J * J = 1) (A : Matrix n n ℂ) (x y : n → ℂ) :
    form J (A *ᵥ x) y = form J x (sharp J A *ᵥ y) := by
  have h : J * sharp J A = Aᴴ * J := by
    rw [sharp, ← mul_assoc, ← mul_assoc, hj, one_mul]
  rw [form, form, star_mulVec, ← dotProduct_mulVec, mulVec_mulVec, mulVec_mulVec, h]

theorem sharp_iff (hj : J * J = 1) (A : Matrix n n ℂ) :
    sharp J A = A ↔ Aᴴ = J * A * J := by
  have h (B : Matrix n n ℂ) : J * (J * B * J) * J = B := by
    rw [← mul_assoc J (J * B) J, ← mul_assoc J J B, hj, one_mul, mul_assoc, hj, mul_one]
  unfold sharp
  constructor
  · intro e
    exact (h _).symm.trans (congrArg (fun B => J * B * J) e)
  · intro e
    rw [e, h]

end Toda.Krein
