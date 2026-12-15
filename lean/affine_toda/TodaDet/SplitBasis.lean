module

public import TodaDet.SplitBasisIndex
public import TodaDet.SplitFeatureResult

/-! Hilbert-space features yield the same countable expansion for
the operator and for the finite channel determinants. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

open scoped Classical

variable {α E : Type*} [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α]
    [SecondCountableTopology α] [TopologicalSpace.MetrizableSpace α] [Nonempty α]
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E]

theorem basis (μ : Measure α) [IsFiniteMeasure μ] {U V : α → E}
    (cu : Continuous U) (cv : Continuous V) {D : ℝ}
    (bu : ∀ x, ‖U x‖ ≤ D) (bv : ∀ x, ‖V x‖ ≤ D) :
    ∃ (ι : Type) (p q : ι → α → ℂ) (B : ℝ), Countable ι ∧
      (∀ i, Continuous (p i)) ∧ (∀ i, Continuous (q i)) ∧
      (∀ x, Summable (fun i => ‖p i x‖^2) ∧ ∑' i, ‖p i x‖^2 ≤ B) ∧
      (∀ x, Summable (fun i => ‖q i x‖^2) ∧ ∑' i, ‖q i x‖^2 ≤ B) ∧
      (∀ x y, HasSum (fun i => p i x * q i y) (inner ℂ (U x) (V y))) ∧
      Tendsto (fun a : Finset ι => (1 + Matrix.of (fun i j : a => ∫ t, q i t * p j t ∂μ)).det)
        atTop (𝓝 (Fredholm.det μ (fun x y => inner ℂ (U x) (V y)))) := by
  obtain ⟨ι,v,hι,o,expan⟩ := coordinates E
  let p := fun i x => inner ℂ (U x) (v i)
  let q := fun i x => inner ℂ (v i) (V x)
  have cp : ∀ i, Continuous (p i) := fun _ => cu.inner continuous_const
  have cq : ∀ i, Continuous (q i) := fun _ => continuous_const.inner cv
  have bp (x : α) : Summable (fun i => ‖p i x‖^2) ∧ ∑' i, ‖p i x‖^2 ≤ D^2 := by
    simp only [p,norm_inner_symm (𝕜 := ℂ) (U x)]
    exact ⟨o.inner_products_summable _,(o.tsum_inner_products_le _).trans
      (pow_le_pow_left₀ (norm_nonneg _) (bu x) _)⟩
  have bq (x : α) : Summable (fun i => ‖q i x‖^2) ∧ ∑' i, ‖q i x‖^2 ≤ D^2 :=
    ⟨o.inner_products_summable _,(o.tsum_inner_products_le _).trans
      (pow_le_pow_left₀ (norm_nonneg _) (bv x) _)⟩
  refine ⟨ι,p,q,D^2,hι,cp,cq,bp,bq,fun x y => expan (U x) (V y),?_⟩
  have b (i) : ∃ C : ℝ, ∀ t, ‖p i t‖ ≤ C ∧ ‖q i t‖ ≤ C := by
    refine ⟨D,fun t => ⟨(norm_inner_le_norm _ _).trans ?_,(norm_inner_le_norm _ _).trans ?_⟩⟩
    · simpa only [o.norm_eq_one,mul_one] using bu t
    · simpa only [o.norm_eq_one,one_mul] using bv t
  have m (x y : α) (i) : ‖p i x * q i y‖ ≤ ‖p i x‖^2 + ‖q i y‖^2 := by
    rw [norm_mul]
    nlinarith [sq_nonneg (‖p i x‖ - ‖q i y‖),sq_nonneg ‖p i x‖,sq_nonneg ‖q i y‖]
  have s (x y) : Summable (fun i => ‖p i x * q i y‖) :=
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (m x y) ((bp x).1.add (bq y).1)
  have u (x y) : ∑' i, ‖p i x * q i y‖ ≤ D^2 + D^2 := by
    refine ((s x y).tsum_le_tsum (m x y) ((bp x).1.add (bq y).1)).trans ?_
    rw [(bp x).1.tsum_add (bq y).1]
    exact add_le_add (bp x).2 (bq y).2
  have e (x y) : ∑' i, p i x * q i y = inner ℂ (U x) (V y) := (expan _ _).tsum_eq
  simpa only [e] using feature_limit (μ := μ) cp cq b (add_nonneg (sq_nonneg D) (sq_nonneg D)) s u

end Toda.SplitDet
