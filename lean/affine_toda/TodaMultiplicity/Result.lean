module

public import TodaMultiplicity.Isolation
public import TodaMultiplicity.Jordan

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
open Toda.Fred
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

open Toda.Sector (Floor)
open Module
variable [SecondCountableTopology E] [SecondCountableTopology F]
  {P : E →ₗ.[ℂ] E} {m : ℝ}
  (p : IsSelfAdjoint P) (lb : Floor P (m^2))
  (h : Ideals (-P) L J w) (s : (m:ℂ)^2 - z ∈ slitPlane)
include p lb h s

/-- Order, rank and algebraic multiplicity agree throughout the free slit
plane. The transmission functions enter only in the final sum rule. -/
theorem slit_multiplicity :
    FiniteDimensional ℂ (roots (perturbed P L J) z) ∧
    meromorphicOrderAt (delta (-P) L J) z = (algebraic (perturbed P L J) z : WithTop ℤ) ∧
    ∀ᶠ ρ in 𝓝[>] (0:ℝ),
      Riesz.space (R (-(perturbed P L J))) z ρ = roots (perturbed P L J) z ∧
      Schatten.HasTrace (Riesz.projection (R (-(perturbed P L J))) z ρ)
        (algebraic (perturbed P L J) z : ℂ) := by
  have a := isolated_slit p lb h s
  have b := LinearPMap.mem_resolventSet_neg_iff.mpr (vacuum p lb s)
  have u := free_graph P
  have v := perturbed_graph P L J
  obtain ⟨f,o⟩ := multiplicity u v h b a
  exact ⟨f,o,(range_root u v h b a).and (projection_trace u v h b a)⟩

/-- Chapter 19, net count, part 1. The identity of germs suffices and
individual poles are permitted at z. -/
theorem chapter_count {ι : Type} [Fintype ι] (X : ι → ℂ → ℂ)
    (hx : ∀ i, MeromorphicAt (X i) z)
    (fac : delta (-P) L J =ᶠ[𝓝[≠] z] fun x => ∏ i, X i x) :
    FiniteDimensional ℂ (roots (perturbed P L J) z) ∧
      (algebraic (perturbed P L J) z : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z :=
  net_count (free_graph P) (perturbed_graph P L J) h
    (LinearPMap.mem_resolventSet_neg_iff.mpr (vacuum p lb s))
    (isolated_slit p lb h s) X hx fac

theorem spectral_chain (hz : z ∈ (perturbed P L J).spectrum) :
    ∃ k : ℕ, meromorphicOrderAt (R (-(perturbed P L J))) z = ((-(k:ℤ)-1 : ℤ) : WithTop ℤ) ∧
      JordanChain (-(perturbed P L J)) z k ∧
      (∀ j, JordanChain (-(perturbed P L J)) z j → j ≤ k) ∧
      k+1 ≤ algebraic (perturbed P L J) z := by
  have b := LinearPMap.mem_resolventSet_neg_iff.mpr (vacuum p lb s)
  have n : delta (-P) L J z = 0 := by
    by_contra e
    have t := (regular (free_graph P) (perturbed_graph P L J) h b).mp e
    exact ((LinearPMap.mem_spectrum_iff _ _).mp hz) (LinearPMap.mem_resolventSet_neg_iff.mp t)
  obtain ⟨k,o,c,v,_,_,le⟩ := longest_chain (free_graph P) (perturbed_graph P L J)
    h b (isolated_slit p lb h s) n
  exact ⟨k,o,c,v,le⟩

end Toda.Mult
