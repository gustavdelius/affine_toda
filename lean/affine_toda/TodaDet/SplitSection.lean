module

public import TodaDet.SplitFeatureResult
public import Mathlib.Topology.Instances.Discrete

/-! Finite sections on a countable discrete space. The integral
representation puts the weights on rows. Sylvester's determinant
identity moves them back to columns. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm


theorem sections {ι : Type} [Countable ι] [MeasurableSpace ι] [MeasurableSingletonClass ι]
    [TopologicalSpace ι] [DiscreteTopology ι] [Nonempty ι] [DecidableEq ι]
    {μ : Measure ι} [IsFiniteMeasure μ] {w : ι → ℝ}
    (int : ∀ f : ι → ℂ, (∃ C : ℝ, ∀ i, ‖f i‖ ≤ C) →
      HasSum (fun i => (w i : ℂ) * f i) (∫ i, f i ∂μ))
    {K : ι → ι → ℂ} (b : ∀ i j, ‖K i j‖ ≤ 1) :
    Tendsto (fun s : Finset ι => (1 + Matrix.of (fun i j : s => K i j * (w j : ℂ))).det)
      atTop (𝓝 (Fredholm.det μ K)) := by
  let p := fun i x => K x i
  let q := fun i x : ι => if x = i then (1 : ℂ) else 0
  have bq (i x) : ‖q i x‖ ≤ 1 := by
    unfold q
    split <;> simp
  have z (i j) : (∫ t, q i t * p j t ∂μ) = (w i : ℂ) * K i j := by
    have h := int (fun t => q i t * p j t) ⟨1,fun t => by
      rw [norm_mul]
      exact (mul_le_of_le_one_left (norm_nonneg _) (bq i t)).trans (b t j)⟩
    have a := hasSum_single (f := fun t => (w t : ℂ) * (q i t * p j t)) i
      (fun t ht => by simp [q,ht])
    simpa [p,q] using h.unique a
  have c (x y) : ∑' i, p i x * q i y = K x y := by
    simp [p,q]
  have d (x y) : HasSum (fun i => ‖p i x * q i y‖) ‖K x y‖ := by
    have h := hasSum_single (f := fun i => ‖p i x * q i y‖) y
      (fun i hi => by simp [q,Ne.symm hi])
    simpa [p,q] using h
  have lim := feature_limit (μ := μ) (p := p) (q := q)
    (fun _ => continuous_of_discreteTopology) (fun _ => continuous_of_discreteTopology)
    (fun i => ⟨1,fun t => ⟨b t i,bq i t⟩⟩) zero_le_one
    (fun x y => (d x y).summable) (fun x y => (d x y).tsum_eq.le.trans (b x y))
  simp only [c,z] at lim
  apply lim.congr'
  filter_upwards with s
  let A := Matrix.of fun i j : s => K i j
  let D := Matrix.diagonal fun i : s => (w i : ℂ)
  have e : Matrix.of (fun i j : s => (w i : ℂ) * K i j) = D * A := by
    ext i j
    simp only [A,D,Matrix.diagonal_mul,Matrix.of_apply]
  have f : Matrix.of (fun i j : s => K i j * (w j : ℂ)) = A * D := by
    ext i j
    simp only [A,D,Matrix.mul_diagonal,Matrix.of_apply]
  rw [e,f,Matrix.det_one_add_mul_comm]

end Toda.SplitDet
