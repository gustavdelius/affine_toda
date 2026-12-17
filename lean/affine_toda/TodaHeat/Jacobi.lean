module

public import TodaContinuum.Trace
public import TodaContinuum.Operator

/-! Resolve each sampled trace into a diagonal and a double integral. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Toda.Fredholm Toda.Minor
open scoped Matrix.Norms.Elementwise
variable {α : Type*} {K J : α → α → ℂ} {F : ℂ → α → α → ℂ} {z : ℂ}

variable {n : ℕ} (s : Fin n → α) (w : Fin n → ℝ)

theorem family_deriv (d : ∀ x y, HasDerivAt (fun u => F u x y) (J x y) z) :
    deriv (family F s w) z = weighted (sample J s) w := by
  apply HasDerivAt.deriv
  apply hasDerivAt_pi.mpr
  intro i
  apply hasDerivAt_pi.mpr
  intro j
  exact ((d (s i) (s j)).mul_const (w j:ℂ)).const_add ((1 : Matrix (Fin n) (Fin n) ℂ) i j)

theorem inverse_entry (nz : (matrix K s w).det ≠ 0) (i j : Fin n) :
    (matrix K s w)⁻¹ i j = (1 : Matrix (Fin n) (Fin n) ℂ) i j -
      ratio K s w (s i) (s j) * w j := by
  have e := congrArg (fun A : Matrix (Fin n) (Fin n) ℂ => A i j)
    (Matrix.nonsing_inv_mul (matrix K s w) (isUnit_iff_ne_zero.mpr nz))
  change ((matrix K s w)⁻¹ * (1 + weighted (sample K s) w)) i j = _ at e
  rw [mul_add,mul_one,Matrix.add_apply,Matrix.mul_apply] at e
  rw [eq_sub_iff_add_eq,sites K s w nz,Matrix.mulVec,dotProduct,Finset.sum_mul]
  simpa only [weighted,sample,Matrix.of_apply,mul_assoc] using e

theorem sample_trace (J : α → α → ℂ) (nz : (matrix K s w).det ≠ 0) :
    ((matrix K s w)⁻¹ * weighted (sample J s) w).trace =
      (∑ i, (w i:ℂ) * J (s i) (s i)) -
      ∑ i, (w i:ℂ) * ∑ j, (w j:ℂ) * (ratio K s w (s i) (s j) * J (s j) (s i)) := by
  rw [Matrix.trace,← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [Matrix.diag_apply,Matrix.mul_apply,inverse_entry s w nz,weighted,sample,
    Matrix.of_apply,sub_mul,Finset.sum_sub_distrib,Matrix.one_apply,ite_mul,one_mul,
    zero_mul,Finset.sum_ite_eq,Finset.mem_univ,ite_true,Finset.mul_sum]
  rw [mul_comm (J (s i) (s i))]
  congr 1
  exact Finset.sum_congr rfl fun j _ => by ring

end Toda.Heat
