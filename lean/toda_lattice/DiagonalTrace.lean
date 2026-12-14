import NuclearTrace
open Filter Topology ContinuousLinearMap MeasureTheory InnerProductSpace
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H X I : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]


omit [CompleteSpace H] in
theorem basis_countable [TopologicalSpace.SeparableSpace H] (b : HilbertBasis I ℂ H) :
    Countable I := by
  apply Pairwise.countable_of_isOpen_disjoint
    (s := fun i => Metric.ball (b i) (1/2)) _ (fun i => Metric.isOpen_ball)
    (fun i => Metric.nonempty_ball.mpr (by norm_num))
  intro i j hij
  apply Set.disjoint_left.mpr
  intro x hx hy
  have h : dist (b i) (b j) < 1 := by
    have h₁ := Metric.mem_ball.mp hx
    have h₂ := Metric.mem_ball.mp hy
    linarith [dist_comm x (b i),dist_triangle (b i) x (b j)]
  rw [dist_eq_norm] at h
  have he := norm_sub_sq (𝕜 := ℂ) (b i) (b j)
  simp [b.orthonormal.inner_eq_zero hij,b.orthonormal.norm_eq_one] at he
  nlinarith [norm_nonneg (b i - b j)]

/-- Diagonal sum in a chosen Hilbert basis. For powers of our transfer
operator the sum converges absolutely and is the same in every basis. -/
def tr (T : H →L[ℂ] H) : ℂ :=
  let b := (exists_hilbertBasis ℂ H).choose_spec.choose
  ∑' i, inner ℂ (b i) (T (b i))

namespace Pair
variable (F : Pair μ H)

omit [CompleteSpace H] in
theorem bessel_bound (b : HilbertBasis I ℂ H) (s : Finset I) (x y : H) :
    ‖∑ i ∈ s, inner ℂ x (b i) * inner ℂ (b i) y‖ ≤ (‖x‖^2 + ‖y‖^2)/2 := by
  refine (norm_sum_le _ _).trans ((Finset.sum_le_sum (g := fun i =>
    (‖inner ℂ (b i) x‖^2 + ‖inner ℂ (b i) y‖^2)/2) (fun i _ => ?_)).trans ?_)
  · rw [norm_mul,norm_inner_symm]
    nlinarith [sq_nonneg (‖inner ℂ (b i) x‖ - ‖inner ℂ (b i) y‖)]
  rw [← Finset.sum_div,Finset.sum_add_distrib]
  exact div_le_div_of_nonneg_right (add_le_add
    (b.orthonormal.sum_inner_products_le x) (b.orthonormal.sum_inner_products_le y)) (by norm_num)

theorem diagonal [TopologicalSpace.SeparableSpace H] (b : HilbertBasis I ℂ H) (A : H →L[ℂ] H) :
    HasSum (fun i => inner ℂ (b i) ((A * F.op) (b i)))
      (∫ p, inner ℂ (F.v p) (A (F.u p)) ∂μ) := by
  have : Countable I := basis_countable b
  let f := fun i p => inner ℂ (F.v p) (b i) * inner ℂ (b i) (A (F.u p))
  have hi (i) : Integrable (f i) μ := by
    simpa only [f,innerSL_apply_apply,map_smul,smul_eq_mul] using
      (innerSL ℂ (b i)).integrable_comp (A.integrable_comp (F.int_vec (b i)))
  have hs (s : Finset I) :
      ∑ i ∈ s, inner ℂ (b i) ((A * F.op) (b i)) = ∫ p, ∑ i ∈ s, f i p ∂μ := by
    rw [integral_finsetSum _ (fun i _ => hi i)]
    exact Finset.sum_congr rfl (fun i _ => F.element _ _ _)
  change Tendsto (fun s : Finset I => ∑ i ∈ s, inner ℂ (b i) ((A * F.op) (b i))) atTop _
  simp_rw [hs]
  refine tendsto_integral_filter_of_dominated_convergence (fun _ => (1+‖A‖^2)/2)
    (Eventually.of_forall fun s => (integrable_finsetSum s (fun i _ => hi i)).aestronglyMeasurable)
    (Eventually.of_forall fun s => Eventually.of_forall fun p => ?_) (integrable_const _)
    (Eventually.of_forall fun p => b.hasSum_inner_mul_inner _ _)
  refine (bessel_bound b s (F.v p) (A (F.u p))).trans ?_
  have hv := F.vb p
  have hu := (A.le_opNorm (F.u p)).trans (mul_le_of_le_one_right (norm_nonneg A) (F.ub p))
  nlinarith [norm_nonneg (F.v p),norm_nonneg (A (F.u p))]

theorem tr_power [TopologicalSpace.SeparableSpace H] (n : ℕ) :
    tr (F.op^(n+1)) = ∫ p, inner ℂ (F.v p) ((F.op^n) (F.u p)) ∂μ := by
  rw [pow_succ]
  exact (F.diagonal (exists_hilbertBasis ℂ H).choose_spec.choose _).tsum_eq

end Pair
end Toda.Transfer
