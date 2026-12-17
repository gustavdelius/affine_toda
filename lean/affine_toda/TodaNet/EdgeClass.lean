module

public import TodaNet.EdgeLift
public import TodaNet.EdgeWeak
public import TodaNet.EdgeGrowth

/-! A left dimension bound and two independent families of leading
directions give a basis for the full weak root space. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.WeakDomain Toda.Asymptotic Submodule

variable {C ι : Type*} [Fintype C] [Fintype ι] {V : ℝ → ι → ι → ℂ}
    {z : ℂ} {p : C → ℕ} {k t : C → ℂ} {e f : C → ι → ℂ}
    (d : ∀ c, Seed V z (p c) (k c) (t c) (e c) (f c))

theorem class_basis (he : LinearIndependent ℂ e) (hf : LinearIndependent ℂ f)
    (ht : ∀ c, 0 < (t c).re) (pot : Potential V) (bound : LeftBound V z (Fintype.card C)) :
    ∃ v : (Σ i, Fin (p i)) → State ι,
      rootSpace V z = (span ℂ (Set.range v) : Set _) ∧ LinearIndependent ℂ v ∧
      Module.finrank ℂ (span ℂ (Set.range v)) = ∑ i, p i ∧
      rootSpace V z = {u | Graph V z u 0} ∧ ∀ j i, v j i =ᵐ[volume] (d j.1).u i := by
  have small : ∀ i, p i ≤ 1 := fun i => (d i).small
  let r (j : Σ c, Fin (p c)) : admissible ι :=
    ⟨(d j.1).u,(d j.1).smooth,((d j.1).one (active j small)).1⟩
  have heads : LinearIndependent ℂ (fun i => (d i).u) :=
    left_independent (κ := k) he (fun i => (d i).incoming)
  have hi : LinearIndependent ℂ (fun i => (r i).val) := heads.comp _ (unique small)
  obtain ⟨T,hT⟩ := extension V z
  let L := twice ι ⊓ square ι leftMeasure
  let B := span ℂ (Set.range (fun i => (r i).val))
  let D := span ℂ (Set.range (fun i => (d i).v))
  have sol (i : C) : T (d i).u = 0 := (hT _ (d i).smooth).trans (d i).solves
  have ker : B ≤ LinearMap.ker T := by
    apply span_le.mpr
    rintro _ ⟨j,rfl⟩
    exact sol j.1
  have rep : roots V z = (B : Set _) := by
    rw [transfer V z T hT]
    refine exhaust T L _ B D ?_ ?_ ?_ ?_ (separates d hf ht) ker ?_
    · exact fun _ hx => ⟨hx.1,fun i => (hx.2 i).mono_measure Measure.restrict_le_self⟩
    · apply span_le.mpr
      rintro _ ⟨j,rfl⟩
      exact ⟨(d j).smoothV,(d j).leftV⟩
    · let K := LinearMap.ker T ⊓ L
      have low : span ℂ (Set.range (fun i => (d i).u)) ≤ K := by
        apply span_le.mpr
        rintro _ ⟨i,rfl⟩
        exact ⟨sol i,(d i).smooth,(d i).left⟩
      obtain ⟨fin,high⟩ := bound K (fun x hx =>
        ⟨hx.2.1,hx.2.2,(hT x hx.2.1).symm.trans (LinearMap.mem_ker.mp hx.1)⟩)
      refine (Submodule.eq_of_le_of_finrank_le low (by rw [finrank_span_eq_card heads]; exact high)).ge.trans ?_
      apply span_le.mpr
      rintro _ ⟨i,rfl⟩
      change (d i).u ∈ B ⊔ D
      by_cases hz : p i = 0
      · rw [← (d i).zero hz]
        exact (show D ≤ B ⊔ D from le_sup_right) (subset_span (Set.mem_range_self i))
      · exact (show B ≤ B ⊔ D from le_sup_left)
          (subset_span ⟨⟨i,0,Nat.pos_of_ne_zero hz⟩,rfl⟩)
    · apply span_le.mpr
      rintro _ ⟨j,rfl⟩
      exact (r j).property
    · apply span_le.mpr
      rintro _ ⟨j,rfl⟩
      exact ⟨(d j.1).v,subset_span (Set.mem_range_self j.1),
        (hT _ (d j.1).smoothV).trans ((d j.1).one (active j small)).2⟩
  have eigen (x) (hx : x ∈ roots V z) : op V z x = 0 := by
    rw [← hT x (hx.1 0).1]
    rw [rep] at hx
    exact ker hx
  obtain ⟨s,li,g⟩ := weak_span r pot rep hi eigen
  refine ⟨_,s,li,?_,g,fun j i => represents (r j) i⟩
  rw [finrank_span_eq_card li, Fintype.card_sigma]
  simp

end Toda.SimpleNet
