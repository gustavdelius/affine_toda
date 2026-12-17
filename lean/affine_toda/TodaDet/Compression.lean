module

public import TodaDet.Normalize
public import TodaDet.OdeProjection
public import TodaDet.SplitFeatureResult
public import Mathlib.Topology.Instances.Discrete

/-! Evaluate any finite compression by a Fredholm series on the
countable set indexing the expansion. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {ι β : Type} {u v : ι → E} {A : E →L[ℂ] E} {d : ℂ}

theorem entry (h : HasSum (fun i => rankOne ℂ (u i) (v i)) A) (x y : E) :
    HasSum (fun i => (↑(‖u i‖ * ‖v i‖) : ℂ) *
      (inner ℂ x (direction (u i)) * inner ℂ (direction (v i)) y)) (inner ℂ x (A y)) := by
  have t := (innerSL ℂ x).hasSum ((ContinuousLinearMap.apply ℂ E y).hasSum h)
  change HasSum (fun i => inner ℂ x (inner ℂ (v i) y • u i)) (inner ℂ x (A y)) at t
  simp only [inner_smul_right] at t
  refine t.congr_fun (fun i => ?_)
  rw [Complex.ofReal_mul,mul_mul_mul_comm,col,row,mul_comm]

theorem small (x y : E) (p : ‖x‖ ≤ 1) (q : ‖y‖ ≤ 1) : ‖inner ℂ x y‖ ≤ 1 :=
  (norm_inner_le_norm _ _).trans ((mul_le_of_le_one_right (norm_nonneg _) q).trans p)

variable [Countable ι] [MeasurableSpace ι] [TopologicalSpace ι] [DiscreteTopology ι]
    [BorelSpace ι] [Nonempty ι] {μ : Measure ι} [IsFiniteMeasure μ]

theorem compression (int : ∀ f : ι → ℂ, (∃ C : ℝ, ∀ i, ‖f i‖ ≤ C) →
      HasSum (fun i => (↑(‖u i‖ * ‖v i‖) : ℂ) * f i) (∫ i, f i ∂μ))
    (h : HasSum (fun i => rankOne ℂ (u i) (v i)) A)
    (e : HilbertBasis β ℂ E) (s : Finset β) :
    Fredholm.det μ (fun i j => inner ℂ (direction (v i)) (Feature.proj e s (direction (u j)))) =
    (1 + Matrix.of (fun i j : s => inner ℂ (e i) (A (e j)))).det := by
  let p (i : s) (t : ι) := inner ℂ (direction (v t)) (e i)
  let q (i : s) (t : ι) := inner ℂ (e i) (direction (u t))
  have bp (i t) : ‖p i t‖ ≤ 1 := small _ _ (direction_bound _) (e.orthonormal.1 i).le
  have bq (i t) : ‖q i t‖ ≤ 1 := small _ _ (e.orthonormal.1 i).le (direction_bound _)
  have z (i j : s) : (∫ t, q i t * p j t ∂μ) = inner ℂ (e i) (A (e j)) :=
    (int _ ⟨1,fun t => by rw [norm_mul]; exact (mul_le_of_le_one_right (norm_nonneg _) (bp j t)).trans (bq i t)⟩).unique
      (entry h _ _)
  refine (SplitDet.split_det (L := fun _ _ => 0) (Y := fun t i => p i t)
    (Q := q) (fun _ => 0) ⟨continuous_const,0,le_rfl,fun _ _ => norm_zero.le⟩
    (fun _ => continuous_of_discreteTopology) (fun _ => continuous_of_discreteTopology)
    zero_le_one (fun t i => bp i t) bq (fun _ _ _ => rfl) ?_).trans ?_
  · intro i j
    simp only [Feature.proj,inner_sum,inner_smul_right,zero_mul,integral_zero,add_zero,zero_add]
    exact Finset.sum_congr rfl (fun _ _ => mul_comm _ _)
  · simp_rw [z]

end Toda.Det
