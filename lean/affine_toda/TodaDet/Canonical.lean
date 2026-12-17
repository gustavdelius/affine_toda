module

public import TodaDet.Compression
public import TodaDet.ProfileAtomic
public import TodaDet.SplitSection

/-! Intrinsic determinant of I + A, by all orthonormal basis compressions.
The limit is independent both of the basis and of the nuclear expansion. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory InnerProductSpace
open scoped Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {ι β : Type} {u v : ι → E} {A : E →L[ℂ] E} {d : ℂ}

def sectionDet (A : E →L[ℂ] E) (e : HilbertBasis β ℂ E) (s : Finset β) :=
  (1 + Matrix.of (fun i j : s => inner ℂ (e i) (A (e j)))).det

theorem NuclearLimit.sections [Countable β] (a : NuclearLimit A d) (e : HilbertBasis β ℂ E) :
    Tendsto (sectionDet A e) atTop (𝓝 d) := by
  obtain ⟨ι,u,v,ct,sm,h,t⟩ := a
  cases isEmpty_or_nonempty ι with
  | inl he =>
    have z : A = 0 := h.unique (hasSum_zero.congr_fun (fun i => isEmptyElim i))
    have r : d = 1 := tendsto_nhds_unique t (by simp)
    rw [z,r]
    apply tendsto_const_nhds.congr'
    filter_upwards with s
    have n : Matrix.of (fun i j : s => inner ℂ (e i) ((0 : E →L[ℂ] E) (e j))) = 0 := by
      ext i j
      simp
    rw [sectionDet,n,add_zero,Matrix.det_one]
  | inr hn =>
    let _ : TopologicalSpace ι := ⊥
    have : DiscreteTopology ι := ⟨rfl⟩
    let _ : MeasurableSpace ι := borel ι
    have : BorelSpace ι := ⟨rfl⟩
    obtain ⟨μ,fin,int⟩ := NuclearDet.atomic (fun i => mul_nonneg (norm_nonneg (u i))
      (norm_nonneg (v i))) sm
    let K := fun i j => inner ℂ (direction (v i)) (direction (u j))
    let G := fun s : Finset β => fun i j =>
      inner ℂ (direction (v i)) (Feature.proj e s (direction (u j)))
    have b (i j) : ‖K i j‖ ≤ 1 := small _ _ (direction_bound _) (direction_bound _)
    have c (s i j) : ‖G s i j‖ ≤ 1 :=
      small _ _ (direction_bound _) ((Feature.proj_norm _ _ _).trans (direction_bound _))
    have l (i j) : Tendsto (fun s => G s i j) atTop (𝓝 (K i j)) :=
      tendsto_const_nhds.inner (Feature.proj_limit e _)
    have r : d = Fredholm.det μ K := by
      apply tendsto_nhds_unique t
      exact (SplitDet.sections int b).congr' (Eventually.of_forall fun s => (gram u v s).symm)
    rw [r]
    exact (SplitDet.det_limit (μ := μ) (G := G) (fun _ => continuous_of_discreteTopology)
      zero_le_one c l).congr' (Eventually.of_forall fun s => compression int h e s)

end Toda.Det
