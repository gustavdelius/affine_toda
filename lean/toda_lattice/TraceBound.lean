import PlanePair
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {X : Type} {T : H →L[ℂ] H} {r s : ℝ}
open InnerProductSpace
variable [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

namespace Pair
variable (F : Pair μ H)

/-- The two-orthonormal-systems criterion for trace class with bound one. -/
theorem trace_bound {I : Type} {e f : I → H} (he : Orthonormal ℂ e)
    (hf : Orthonormal ℂ f) (s : Finset I) :
    ∑ i ∈ s, ‖inner ℂ (e i) (F.op (f i))‖ ≤ 1 := by
  simp_rw [matrix_element]
  refine (Finset.sum_le_sum fun i _ => norm_integral_le_integral_norm _).trans ?_
  rw [← integral_finsetSum s (fun i _ => (F.int_scalar (f i) (e i)).norm)]
  have hi := integrable_finsetSum s (fun i _ => (F.int_scalar (f i) (e i)).norm)
  refine (integral_mono hi (integrable_const (1:ℝ)) (fun p => ?_)).trans_eq (by simp)
  change ∑ i ∈ s, ‖inner ℂ (F.v p) (f i) * inner ℂ (e i) (F.u p)‖ ≤ 1
  refine (Finset.sum_le_sum (g := fun i =>
    (‖inner ℂ (f i) (F.v p)‖^2 + ‖inner ℂ (e i) (F.u p)‖^2)/2)
    (fun i _ => ?_)).trans ?_
  · rw [norm_mul,norm_inner_symm]
    nlinarith [sq_nonneg (‖inner ℂ (f i) (F.v p)‖ - ‖inner ℂ (e i) (F.u p)‖)]
  rw [← Finset.sum_div,Finset.sum_add_distrib]
  have h₁ := hf.sum_inner_products_le (s := s) (F.v p)
  have h₂ := he.sum_inner_products_le (s := s) (F.u p)
  nlinarith [F.ub p, F.vb p, norm_nonneg (F.u p), norm_nonneg (F.v p)]

end Pair
end Toda.Transfer
