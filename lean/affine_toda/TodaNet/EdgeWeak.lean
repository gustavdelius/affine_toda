module

public import TodaProof.WeakRoots

/-! Transport an independent family of classical eigenfunctions to weak
equivalence classes, retaining both the span and the absence of longer chains. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Toda.Domain Toda.Spectrum Toda.WeakDomain MeasureTheory Submodule

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}

theorem weak_span {A : Type*} [Fintype A] (r : A → admissible ι) (pot : Potential V)
    (rep : roots V z = (span ℂ (Set.range (fun i => (r i).val)) : Set _))
    (hi : LinearIndependent ℂ (fun i => (r i).val))
    (sol : ∀ x ∈ roots V z, op V z x = 0) :
    rootSpace V z = (span ℂ (Set.range (fun i => toClasses (r i))) : Set _) ∧
    LinearIndependent ℂ (fun i => toClasses (r i)) ∧
    rootSpace V z = {u | Graph V z u 0} := by
  refine ⟨?_,in_classes (v := fun i => (r i).val) (fun i => (r i).property) hi,?_⟩
  · have eq (g : admissible ι) : g.val ∈ roots V z ↔
        ∃ a : A → ℂ, ∑ j, a j • r j = g := by
      rw [rep]
      change g.val ∈ span ℂ (Set.range (fun i => (r i).val)) ↔ _
      rw [mem_span_range_iff_exists_fun ℂ]
      apply exists_congr
      intro a
      have v : (admissible ι).subtype (∑ j, a j • r j) =
          ∑ j, a j • (r j).val := by
        rw [map_sum]
        exact Finset.sum_congr rfl fun j _ => by rw [map_smul]; rfl
      rw [← v]
      exact Subtype.val_injective.eq_iff
    rw [equivalence pot]
    ext g
    change (∃ f : admissible ι, f.val ∈ roots V z ∧ toClasses f = g) ↔
      g ∈ span ℂ (Set.range (fun i => toClasses (r i)))
    rw [mem_span_range_iff_exists_fun ℂ]
    constructor
    · rintro ⟨f,hf,rfl⟩
      obtain ⟨a,rfl⟩ := (eq f).mp hf
      exact ⟨a, by simp only [map_sum, map_smul]⟩
    · rintro ⟨a,rfl⟩
      exact ⟨_, (eq _).mpr ⟨a,rfl⟩, by simp only [map_sum, map_smul]⟩
  · ext u
    constructor
    · intro h
      rw [equivalence pot] at h
      obtain ⟨f,hf,rfl⟩ := h
      simpa only [Set.mem_ofPred_eq,map_zero] using included pot f 0 (sol _ hf)
    · intro h
      exact ⟨1,0,h,rfl⟩

end Toda.SimpleNet
