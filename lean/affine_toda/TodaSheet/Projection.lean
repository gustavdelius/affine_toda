module

public import TodaSheet.Local
public import TodaSheet.WeightBlock

/-! Physical Riesz projections. The contour rank, the multiplicity
in the weak graph, and the zero order of the determinant agree. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.Riesz (Resolves projection space part)
open Toda.Weight (rel)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem physical_resolvent (hz : z ∈ sheet h m) :
    ∃ R : ℂ → plane h →L[ℂ] plane h, Resolves (rel m a ξ z) R z ∧ MeromorphicAt R z := by
  have := complete h
  obtain ⟨K,k,p,q⟩ := meromorphic hm ha reg hz
  refine ⟨_,?_,Schur.restrict_meromorphic (plane h) p k⟩
  filter_upwards [q] with w t
  intro x y
  rw [rel,FreeMode.shift _ z w,t _ _ ((plane h).sub_mem y.property
    ((plane h).smul_mem _ x.property))]
  exact ⟨fun g => Subtype.ext g,fun g => congrArg Subtype.val g⟩

theorem contour_rank (hz : z ∈ sheet h m) :
    ∃ R : ℂ → plane h →L[ℂ] plane h, Resolves (rel m a ξ z) R z ∧ MeromorphicAt R z ∧
    ∀ᶠ r in 𝓝[>] (0:ℝ),
      (∀ x, projection R z r (projection R z r x) = projection R z r x) ∧
      Set.range (projection R z r) = {u | rel m a ξ z u 0} ∧
      FiniteDimensional ℂ (space R z r) ∧
      Module.finrank ℂ (space R z r) = Net.multiplicity m a ξ z ∧
      analyticOrderAt (determinant m a ξ) z = Module.finrank ℂ (space R z r) ∧
      part R z r = 0 := by
  have := complete h
  obtain ⟨R,t,p⟩ := physical_resolvent hm ha reg hz
  refine ⟨R,t,p,?_⟩
  filter_upwards [Weight.block hm ha reg hz t p] with r e
  obtain ⟨i,g,d,k,o⟩ := e
  exact ⟨i,g,d,k,by rw [k,Det.order hm ha reg hz],o⟩

end Toda.Sheet
