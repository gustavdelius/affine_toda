module

public import TodaProof.Classes
public import TodaProof.Classification

/-! The basis and dimension after passing to L² equivalence classes. -/
@[expose] public section
noncomputable section
namespace Toda.Spectrum
open Toda.Domain Toda.Jordan MeasureTheory Submodule

variable {C ι : Type*} [Fintype C] [Fintype ι] {V : ℝ → ι → ι → ℂ}
  {z : ℂ} {p : C → ℕ} {q : C → ι → ℝ → Taylor}

def represented (V : ℝ → ι → ι → ℂ) (z : ℂ) :
    Set (ι → Lp ℂ 2 (volume : Measure ℝ)) :=
  {g | ∃ f : admissible ι, f.val ∈ roots V z ∧ toClasses f = g}

def representative (d : Channels V z p q) (a : Σ c, Fin (p c)) : admissible ι :=
  ⟨χ (q a.1) a.2, smooth d a.1 a.2, fun i => square_integrable (d.tails a.1 i) a.2.isLt⟩

def classVector (d : Channels V z p q) (a : Σ c, Fin (p c)) := toClasses (representative d a)

theorem class_basis (d : Channels V z p q) (bound : LeftBound V z (Fintype.card C)) :
    represented V z = (span ℂ (Set.range (classVector d)) : Set _) ∧
    LinearIndependent ℂ (classVector d) ∧
    Module.finrank ℂ (span ℂ (Set.range (classVector d))) = ∑ c, p c := by
  let w := fun c => χ (q c)
  obtain ⟨rep,hi,_⟩ := complete d bound
  have li : LinearIndependent ℂ (classVector d) :=
    in_classes (v := vectors w p) (fun a => (representative d a).property) hi
  refine ⟨?_, li, ?_⟩
  · have eq (g : admissible ι) : g.val ∈ roots V z ↔
        ∃ a : (Σ c, Fin (p c)) → ℂ, ∑ j, a j • representative d j = g := by
      rw [rep]
      change g.val ∈ span ℂ (Set.range (vectors w p)) ↔ _
      rw [mem_span_range_iff_exists_fun ℂ]
      apply exists_congr
      intro a
      have v : (admissible ι).subtype (∑ j, a j • representative d j) =
          ∑ j, a j • vectors w p j := by
        rw [map_sum]
        exact Finset.sum_congr rfl fun j _ => by rw [map_smul]; rfl
      rw [← v]
      exact Subtype.val_injective.eq_iff
    ext g
    change (∃ f : admissible ι, f.val ∈ roots V z ∧ toClasses f = g) ↔
      g ∈ span ℂ (Set.range (classVector d))
    rw [mem_span_range_iff_exists_fun ℂ]
    constructor
    · rintro ⟨f,hf,rfl⟩
      obtain ⟨a,rfl⟩ := (eq f).mp hf
      exact ⟨a, by simp only [map_sum, map_smul, classVector]⟩
    · rintro ⟨a,rfl⟩
      exact ⟨_, (eq _).mpr ⟨a,rfl⟩, by simp only [map_sum, map_smul, classVector]⟩
  · rw [finrank_span_eq_card li, Fintype.card_sigma]
    simp

end Toda.Spectrum
