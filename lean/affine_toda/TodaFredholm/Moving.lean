module

public import TodaDet.Intrinsic

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Toda.Det
variable {ι β : Type} [Countable ι] [Nonempty ι] [MeasurableSpace ι]
  [TopologicalSpace ι] [DiscreteTopology ι] [BorelSpace ι]
  {μ : Measure ι} [IsFiniteMeasure μ] {w : ι → ℝ} {D : ℝ}

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem compressed (int : ∀ f : ι → ℂ, (∃ C : ℝ, ∀ i, ‖f i‖ ≤ C) →
      HasSum (fun i => (w i : ℂ) * f i) (∫ i, f i ∂μ))
    {u v : ι → E} (d : 1 ≤ D) (hu : ∀ i, ‖u i‖ ≤ D) (hv : ∀ i, ‖v i‖ ≤ 1)
    (h : ∀ x y : E, HasSum (fun i => (w i : ℂ) *
      (inner ℂ x (u i) * inner ℂ (v i) y)) (inner ℂ x (A y)))
    (e : HilbertBasis β ℂ E) (s : Finset β) :
    Fredholm.det μ (fun i j => inner ℂ (v i) (Feature.proj e s (u j))) =
      sectionDet A e s := by
  let p (i : s) (t : ι) := inner ℂ (v t) (e i)
  let q (i : s) (t : ι) := inner ℂ (e i) (u t)
  have bp (i t) : ‖p i t‖ ≤ 1 := small _ _ (hv _) (e.orthonormal.1 i).le
  have bq (i t) : ‖q i t‖ ≤ D := (norm_inner_le_norm _ _).trans (by
    rw [e.orthonormal.1,one_mul]; exact hu _)
  have z (i j : s) : (∫ t, q i t * p j t ∂μ) = inner ℂ (e i) (A (e j)) :=
    (int _ ⟨D,fun t => by rw [norm_mul]; exact
      (mul_le_of_le_one_right (norm_nonneg _) (bp j t)).trans (bq i t)⟩).unique (h _ _)
  refine (SplitDet.split_det (L := fun _ _ => 0) (Y := fun t i => p i t)
    (Q := q) (fun _ => 0) ⟨continuous_const,0,le_rfl,fun _ _ => norm_zero.le⟩
    (fun _ => continuous_of_discreteTopology) (fun _ => continuous_of_discreteTopology)
    (zero_le_one.trans d) (fun t i => (bp i t).trans d) bq (fun _ _ _ => rfl) ?_).trans ?_
  · intro i j
    simp only [Feature.proj,inner_sum,inner_smul_right,zero_mul,integral_zero,add_zero,zero_add]
    exact Finset.sum_congr rfl (fun _ _ => mul_comm _ _)
  · simp_rw [z]
    rfl

def projection (e : HilbertBasis β ℂ E) (s : Finset β) : E →L[ℂ] E :=
  ∑ i : s, rankOne ℂ (e i) (e i)

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem projection_apply (e : HilbertBasis β ℂ E) (s : Finset β) (x : E) :
    projection e s x = Feature.proj e s x := by
  simp [projection,rankOne_apply,Feature.proj]

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem projection_tendsto (e : HilbertBasis β ℂ E) {f : Finset β → E} {x : E}
    (t : Tendsto f atTop (𝓝 x)) :
    Tendsto (fun s => Feature.proj e s (f s)) atTop (𝓝 x) := by
  apply (Feature.proj_limit e x).congr_dist
  apply squeeze_zero (fun _ => dist_nonneg) _ (tendsto_iff_dist_tendsto_zero.mp t)
  intro s
  rw [dist_comm,dist_eq_norm,dist_eq_norm,← projection_apply,← projection_apply,← map_sub,projection_apply]
  exact Feature.proj_norm _ _ _

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem moving [Countable β] (int : ∀ f : ι → ℂ, (∃ C : ℝ, ∀ i, ‖f i‖ ≤ C) →
      HasSum (fun i => (w i : ℂ) * f i) (∫ i, f i ∂μ))
    {u : Finset β → ι → E} {v r : ι → E} {T : Finset β → E →L[ℂ] E}
    (d : 1 ≤ D) (hu : ∀ s i, ‖u s i‖ ≤ D) (hv : ∀ i, ‖v i‖ ≤ 1)
    (t : ∀ i, Tendsto (fun s => u s i) atTop (𝓝 (r i)))
    (h : ∀ s (x y : E), HasSum (fun i => (w i : ℂ) *
      (inner ℂ x (u s i) * inner ℂ (v i) y)) (inner ℂ x (T s y)))
    (e : HilbertBasis β ℂ E) :
    Tendsto (fun s => sectionDet (T s) e s) atTop
      (𝓝 (Fredholm.det μ (fun i j => inner ℂ (v i) (r j)))) := by
  let G := fun s i j => inner ℂ (v i) (Feature.proj e s (u s j))
  have b (s i j) : ‖G s i j‖ ≤ D := (norm_inner_le_norm _ _).trans
    ((mul_le_of_le_one_left (norm_nonneg _) (hv i)).trans
      ((Feature.proj_norm _ _ _).trans (hu s j)))
  exact (SplitDet.det_limit (μ := μ) (G := G) (fun _ => continuous_of_discreteTopology)
    (zero_le_one.trans d) b (fun _ j => tendsto_const_nhds.inner (projection_tendsto e (t j)))).congr'
      (Eventually.of_forall fun s => compressed int d (hu s) hv (h s) e s)

end Toda.Fred
