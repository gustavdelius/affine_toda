module

public import TodaDet.ProfileNuclear
public import TodaDet.SplitBasis
public import Mathlib.Analysis.InnerProductSpace.LinearMap

/-! The same expansion converges absolutely in operator norm and
evaluates the integral series by ordinary finite determinants. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory InnerProductSpace
open scoped Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]

def NuclearLimit (A : E →L[ℂ] E) (d : ℂ) : Prop :=
  ∃ (ι : Type) (u v : ι → E), Countable ι ∧
    Summable (fun i => ‖u i‖ * ‖v i‖) ∧
    HasSum (fun i => rankOne ℂ (u i) (v i)) A ∧
    Tendsto (fun s : Finset ι =>
      (1 + Matrix.of (fun i j : s => inner ℂ (v i) (u j))).det) atTop (𝓝 d)

theorem norm_sum {ι : Type} {u v : ι → E} {A : E →L[ℂ] E}
    (s : Summable (fun i => ‖u i‖ * ‖v i‖))
    (e : ∀ f, HasSum (fun i => inner ℂ (v i) f • u i) (A f)) :
    HasSum (fun i => rankOne ℂ (u i) (v i)) A := by
  have t : Summable (fun i => rankOne ℂ (u i) (v i)) := by
    apply Summable.of_norm
    simpa only [norm_rankOne] using s
  convert t.hasSum using 1
  ext f
  exact (e f).unique ((ContinuousLinearMap.apply ℂ E f).hasSum t.hasSum)

variable {α : Type} [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α]
    [SecondCountableTopology α] [TopologicalSpace.MetrizableSpace α] [Nonempty α]
    [SecondCountableTopology E]

theorem by_features (μ : Measure α) [IsFiniteMeasure μ] {K : α → α → ℂ} (h : Minor.Good K)
    {U V : α → E} (cu : Continuous U) (cv : Continuous V) {D : ℝ}
    (bu : ∀ x, ‖U x‖ ≤ D) (bv : ∀ x, ‖V x‖ ≤ D)
    (k : ∀ x y, inner ℂ (U x) (V y) = K x y) :
    NuclearLimit (Minor.operator μ h) (Fredholm.det μ K) := by
  obtain ⟨ι,p,q,B,ct,cp,cq,bp,bq,ex,lim⟩ := SplitDet.basis μ cu cv bu bv
  simp_rw [k] at ex lim
  obtain ⟨u,v,_,_,s,e,t⟩ := NuclearDet.expansion μ h p q cp cq bp bq ex
  refine ⟨ι,u,v,ct,s,norm_sum s t,?_⟩
  simp_rw [e]
  exact lim

end Toda.Det
