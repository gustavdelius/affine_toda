module

public import TodaResolvent.RieszFinite

/-! The finite resolvent difference factors through the Birman–Schwinger space. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz

open Matrix Filter Topology
open scoped Matrix.Norms.Elementwise

section Physical
variable {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
variable (A : Matrix ι ι ℂ) (L : Matrix κ ι ℂ) (B : Matrix ι κ ℂ) {w : ℂ}

theorem woodbury (ha : A.det ≠ 0) (hb : (1 + L * A⁻¹ * B).det ≠ 0) :
    (A + B * L)⁻¹ = A⁻¹ - A⁻¹ * B * (1 + L * A⁻¹ * B)⁻¹ * L * A⁻¹ := by
  have h : (A + B * L) * A⁻¹ = 1 + B * L * A⁻¹ := by
    rw [Matrix.add_mul, Matrix.mul_nonsing_inv A (isUnit_iff_ne_zero.mpr ha)]
  have e : (A + B * L) * (A⁻¹ * B) = B * (1 + L * A⁻¹ * B) := by
    rw [← Matrix.mul_assoc, h, Matrix.add_mul, Matrix.one_mul, Matrix.mul_add, Matrix.mul_one]
    simp only [Matrix.mul_assoc]
  apply Matrix.inv_eq_right_inv
  rw [Matrix.mul_sub, h, ← Matrix.mul_assoc, ← Matrix.mul_assoc, ← Matrix.mul_assoc, e,
      Matrix.mul_nonsing_inv_cancel_right _ _ (isUnit_iff_ne_zero.mpr hb), add_sub_cancel_right]

theorem comparison (ha : (free A w).det ≠ 0) (hb : perturb A L B w ≠ 0) :
    (free A w)⁻¹ - (free (A + B * L) w)⁻¹ =
      (free A w)⁻¹ * B * (1 + L * (free A w)⁻¹ * B)⁻¹ * L * (free A w)⁻¹ := by
  rw [show free (A + B * L) w = free A w + B * L from add_sub_right_comm _ _ _,
      woodbury _ L B ha hb, sub_sub_cancel]

theorem auxiliary_log (ha : (free A w).det ≠ 0) (hb : perturb A L B w ≠ 0) :
    logDeriv (perturb A L B) w =
      ((1 + L * (free A w)⁻¹ * B)⁻¹ * L * (free A w)⁻¹ * (free A w)⁻¹ * B).trace := by
  rw [finite_log A L B ha hb, comparison A L B ha hb]
  simp only [Matrix.mul_assoc]
  rw [← Matrix.mul_assoc, trace_mul_comm]
  simp only [Matrix.mul_assoc]

end Physical

end Toda.Riesz
