module

public import TodaFredholm.Result

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

open Toda.Channel
variable [SecondCountableTopology F] {ι : Type} [Fintype ι] {m : ι → ℝ}
  (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
  (h : Ideals B L J w) (C : ι → Channels)
  (fac : Factorizes m (transmission ∘ C) (delta B L J))
  (s : physical m z) (b : -z ∈ B.resolventSet)
include p q h C fac s b

/-- Even with complex channel roots, a free regular physical point has
a punctured neighborhood in the perturbed resolvent set. -/
theorem isolated :
    ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet := by
  have e := eventually_all.mpr (fun i => level_punctured (level_hypotheses (C i)) (s i))
  filter_upwards [e,(free_near b).filter_mono nhdsWithin_le_nhds] with x hx bx
  apply (regular p q h bx).mp
  rw [fac x (fun i => (hx i).1) (fun i => (hx i).2)]
  exact Finset.prod_ne_zero_iff.mpr fun i _ => (hx i).2

/-- Coincident poles and zeros are counted with their signs before testing
for the presence of an eigenvector. -/
theorem eigen_iff_positive :
    (∃ x : A.domain, (x : E) ≠ 0 ∧ A x = (-z) • (x : E)) ↔
      0 < ∑ i, meromorphicOrderAt (transmission (C i)) (momentum (m i) z) := by
  rw [← zero_iff p q h b,← determinant_order h C fac s b]
  have a := h.analytic b
  rw [← tendsto_zero_iff_meromorphicOrderAt_pos a.meromorphicAt]
  have t := a.continuousAt.continuousWithinAt (s := {z}ᶜ) |>.tendsto
  exact ⟨fun e => e ▸ t,fun r => tendsto_nhds_unique t r⟩

end Toda.Fred
