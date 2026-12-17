module

public import TodaDet.ProfileNuclearBounds
public import Mathlib.MeasureTheory.Integral.DominatedConvergence
public import Mathlib.Order.Filter.AtTopBot.CountablyGenerated

/-! The kernel expansion acts term by term on any square-integrable input. -/
@[expose] public section
noncomputable section
namespace Toda.NuclearDet
open Filter Topology MeasureTheory Complex
open scoped ComplexConjugate
variable {α ι : Type*} {p q : ι → α → ℂ} {K : α → α → ℂ} {B : ℝ}

variable [Countable ι] [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ]
  {u v : ι → Lp ℂ 2 μ}

omit [Countable ι] [IsFiniteMeasure μ] in
theorem pair (hv : ∀ i, v i =ᵐ[μ] (fun y => conj (q i y))) (i : ι)
    (f : Lp ℂ 2 μ) {g : α → ℂ} (e : f =ᵐ[μ] g) :
    inner ℂ (v i) f = ∫ y, q i y * g y ∂μ := by
  rw [MeasureTheory.L2.inner_def]
  apply integral_congr_ae
  filter_upwards [hv i,e] with y a b
  rw [RCLike.inner_apply',a,b,starRingEnd_self_apply]

theorem act
    (bp : ∀ x, Summable (fun i => ‖p i x‖^2) ∧ ∑' i, ‖p i x‖^2 ≤ B)
    (bq : ∀ x, Summable (fun i => ‖q i x‖^2) ∧ ∑' i, ‖q i x‖^2 ≤ B)
    (expan : ∀ x y, HasSum (fun i => p i x * q i y) (K x y))
    (hv : ∀ i, v i =ᵐ[μ] (fun y => conj (q i y))) (f : Lp ℂ 2 μ) (x : α) :
    HasSum (fun i => inner ℂ (v i) f * p i x) (Minor.action μ K f x) := by
  have int (i) : Integrable (fun y => q i y * f y) μ := by
    apply (MeasureTheory.L2.integrable_inner (𝕜 := ℂ) (v i) f).congr
    filter_upwards [hv i] with y e
    rw [RCLike.inner_apply',e,starRingEnd_self_apply]
  let F := fun (s : Finset ι) y => ∑ i ∈ s, p i x * (q i y * f y)
  have t : Tendsto (fun s => ∫ y, F s y ∂μ) atTop (𝓝 (Minor.action μ K f x)) := by
    refine tendsto_integral_filter_of_dominated_convergence (F := F) (μ := μ)
      (f := fun y => K x y * f y) (fun y => (B+B)*‖f y‖)
      (Eventually.of_forall fun s => (integrable_finsetSum s fun i _ =>
        (int i).const_mul (p i x)).aestronglyMeasurable) ?_
      (((Lp.memLp f).integrable (by norm_num)).norm.const_mul _) ?_
    · refine Eventually.of_forall fun s => Eventually.of_forall fun y => ?_
      calc
        ‖F s y‖ ≤ ∑ i ∈ s, ‖p i x * (q i y * f y)‖ := norm_sum_le _ _
        _ ≤ ∑ i ∈ s, (‖p i x‖^2 + ‖q i y‖^2) * ‖f y‖ := by
          refine Finset.sum_le_sum fun i _ => ?_
          rw [← mul_assoc,norm_mul,norm_mul]
          exact mul_le_mul_of_nonneg_right (productBound _ _) (norm_nonneg _)
        _ ≤ (B+B) * ‖f y‖ := by
          rw [← Finset.sum_mul,Finset.sum_add_distrib]
          exact mul_le_mul_of_nonneg_right (add_le_add (partialBound bp s x)
            (partialBound bq s y)) (norm_nonneg _)
    · refine Eventually.of_forall fun y => ?_
      have r : HasSum (fun i => p i x * (q i y * f y)) (K x y * f y) := by
        simp_rw [← mul_assoc]
        exact (expan x y).mul_right (f y)
      exact r
  have e (s : Finset ι) : (∫ y, F s y ∂μ) = ∑ i ∈ s, inner ℂ (v i) f * p i x := by
    unfold F
    rw [integral_finsetSum _ (fun i _ => (int i).const_mul (p i x))]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [integral_const_mul,pair hv i f (Filter.EventuallyEq.rfl),mul_comm]
  simp_rw [e] at t
  exact t

end Toda.NuclearDet
