import Symmetry

open MeasureTheory
open scoped ENNReal ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda

variable {D J : Type} [Fintype D] [Fintype J]

theorem vertex_parity (q x : Field D) : vertex q (-x) = conj (vertex q x) := by
  simp [vertex, inner_neg_left, ← Complex.exp_conj]

theorem weight_parity (b : J → ℝ) (q : J → Field D) (x : Field D) :
    weight b q (-x) = conj (weight b q x) := by
  simp [weight, vertex_parity, ← Complex.exp_conj]

theorem half_product (b : J → ℝ) (q : J → Field D) (x : Field D) :
    weight (fun j => b j / 2) q x * weight (fun j => b j / 2) q x = weight b q x := by
  rw [weight, weight, ← Complex.exp_add, ← Finset.sum_add_distrib]
  congr 1
  apply Finset.sum_congr rfl
  intro j _
  push_cast
  ring

/-- Normalizing a finite Gaussian integral by the free integral. -/
theorem free_normalization [DecidableEq D] (C : Matrix D D ℝ)
    (b : J → ℝ) (q : J → Field D) {r : ℝ} (hr : 0 < r) :
    let μ := ENNReal.ofReal r • free C
    (∫ x, weight b q x ∂μ) / (∫ _x, (1:ℂ) ∂μ) = partition C b q := by
  intro μ
  unfold μ
  rw [integral_smul_measure, integral_smul_measure, integral_const, probReal_univ,
    ENNReal.toReal_ofReal hr.le, one_smul, Complex.real_smul, Complex.real_smul, mul_one,
    mul_div_cancel_left₀ _ (Complex.ofReal_ne_zero.mpr hr.ne')]
  rfl

end Toda
