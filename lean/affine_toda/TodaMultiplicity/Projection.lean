module

public import TodaMultiplicity.Circle
public import TodaMultiplicity.Rank
public import TodaResolvent.RieszBlock

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

open Module
variable {z : ℂ} {R R₀ : ℂ → E →L[ℂ] E} {d : ℂ → ℂ} {G : E → E → Prop}

/-- The range includes all Jordan chains, with no diagonalizability hypothesis. -/
structure Count (G : E → E → Prop) (R : ℂ → E →L[ℂ] E) (d : ℂ → ℂ) (z : ℂ) (r : ℝ) : Prop where
  idem : ∀ x, Riesz.projection R z r (Riesz.projection R z r x) = Riesz.projection R z r x
  roots : Set.range (Riesz.projection R z r) = {x | ∃ n, Riesz.tower G n x}
  finite : FiniteDimensional ℂ (Riesz.space R z r)
  trace : Schatten.HasTrace (Riesz.projection R z r) (finrank ℂ (Riesz.space R z r) : ℂ)
  order : meromorphicOrderAt d z = (finrank ℂ (Riesz.space R z r) : WithTop ℤ)

/-- Convert the residue of the logarithmic derivative to a dimension using
the Hilbert trace on the physical space. -/
theorem projection_count (res : Riesz.Resolves G R z) (free : AnalyticAt ℂ R₀ z)
    (mer : MeromorphicAt R z)
    (tr : ∀ᶠ w in 𝓝[≠] z, Schatten.HasTrace (R₀ w - R w) (logDeriv d w))
    (bd : ∀ᶠ w in 𝓝[≠] z, ∃ C : ℝ, ∀ᶠ y in 𝓝 w, (R₀ y - R y).nuclearENorm.toReal ≤ C)
    (hd : MeromorphicAt d z) (nz : ∀ᶠ w in 𝓝[≠] z, d w ≠ 0) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), Count G R d z r := by
  have nt : meromorphicOrderAt d z ≠ ⊤ := fun e =>
    (nz.and (meromorphicOrderAt_eq_top_iff.mp e)).exists.elim fun _ h => h.1 h.2
  lift meromorphicOrderAt d z to ℤ using nt with n hn
  filter_upwards [residue free mer tr bd hd hn.symm,Riesz.spectral res mer] with r t s
  obtain ⟨f,e⟩ := projection_rank s.1 t
  change (n : ℂ) = (finrank ℂ (Riesz.space R z r) : ℂ) at e
  have v : n = (finrank ℂ (Riesz.space R z r) : ℤ) := by exact_mod_cast e
  refine ⟨s.1,s.2.1,f,?_,?_⟩
  · rwa [← e]
  · rw [← hn,v]
    simp

omit [SecondCountableTopology E] [CompleteSpace E] in
theorem Count.range_eq {r : ℝ} (c : Count G R d z r) {S : Submodule ℂ E}
    (h : ∀ x, x ∈ S ↔ ∃ n, Riesz.tower G n x) : Riesz.space R z r = S := by
  ext x
  change x ∈ Set.range (Riesz.projection R z r) ↔ _
  rw [c.roots]
  exact (h x).symm

end Toda.Mult
