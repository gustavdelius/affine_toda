module

public import TodaDet.SplitFeature
public import TodaDet.SplitResult
public import Mathlib.Order.Filter.AtTopBot.CountablyGenerated

/-! Approximation by determinants in the feature index. The individual
bounds may depend on the feature, and only the absolute kernel sum
is required to have a uniform bound. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm


variable {α ι : Type*} [MeasurableSpace α] [TopologicalSpace α]
    [BorelSpace α] [SecondCountableTopology α] [TopologicalSpace.MetrizableSpace α]
    [Nonempty α] [DecidableEq ι] {μ : Measure α} [IsFiniteMeasure μ] {p q : ι → α → ℂ}

theorem feature_finite (cp : ∀ i, Continuous (p i)) (cq : ∀ i, Continuous (q i))
    (b : ∀ i, ∃ D : ℝ, ∀ t, ‖p i t‖ ≤ D ∧ ‖q i t‖ ≤ D) (s : Finset ι) :
    Fredholm.det μ (fun x y => ∑ i ∈ s, p i x * q i y) =
      (1 + Matrix.of (fun i j : s => ∫ t, q i t * p j t ∂μ)).det := by
  choose D d using b
  have h (i : s) : D i ≤ ∑ j ∈ s, |D j| :=
    (le_abs_self _).trans (Finset.single_le_sum (f := fun j => |D j|)
      (fun _ _ => abs_nonneg _) i.property)
  refine split_det (L := fun _ _ => 0) (Y := fun t (i : s) => p i t)
    (Q := fun i : s => q i) (fun _ => 0) ?_ (fun i => cp i) (fun i => cq i)
    (Finset.sum_nonneg (s := s) (f := fun j => |D j|) fun _ _ => abs_nonneg _)
    (fun t i => (d i t).1.trans (h i)) (fun i t => (d i t).2.trans (h i))
    (fun _ _ _ => rfl) ?_
  · exact ⟨continuous_const, 0, le_rfl, fun _ _ => norm_zero.le⟩
  · intro x y
    simpa only [zero_mul,integral_zero,add_zero,zero_add] using
      (s.sum_coe_sort (fun i => p i x * q i y)).symm

theorem feature_limit [Countable ι] (cp : ∀ i, Continuous (p i)) (cq : ∀ i, Continuous (q i))
    (b : ∀ i, ∃ D : ℝ, ∀ t, ‖p i t‖ ≤ D ∧ ‖q i t‖ ≤ D)
    {B : ℝ} (hB : 0 ≤ B) (s : ∀ x y, Summable (fun i => ‖p i x * q i y‖))
    (u : ∀ x y, ∑' i, ‖p i x * q i y‖ ≤ B) :
    Tendsto (fun a : Finset ι => (1 + Matrix.of (fun i j : a => ∫ t, q i t * p j t ∂μ)).det)
      atTop (𝓝 (Fredholm.det μ (fun x y => ∑' i, p i x * q i y))) := by
  have c (a : Finset ι) :
      Continuous (Function.uncurry (fun x y => ∑ i ∈ a, p i x * q i y)) :=
    continuous_finsetSum _ fun i _ => ((cp i).comp continuous_fst).mul ((cq i).comp continuous_snd)
  have z (a : Finset ι) (x y : α) : ‖∑ i ∈ a, p i x * q i y‖ ≤ B :=
    (norm_sum_le _ _).trans (((s x y).sum_le_tsum a (fun i _ => norm_nonneg _)).trans (u x y))
  have v (x y : α) : Tendsto (fun a : Finset ι => ∑ i ∈ a, p i x * q i y)
      atTop (𝓝 (∑' i, p i x * q i y)) := (s x y).of_norm.hasSum
  exact (det_limit (μ := μ) c hB z v).congr' (Eventually.of_forall (feature_finite cp cq b))

end Toda.SplitDet
