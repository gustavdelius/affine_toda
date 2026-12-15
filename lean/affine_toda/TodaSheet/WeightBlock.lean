module

public import TodaSheet.WeightTower
public import TodaResolvent.RieszBlock

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

open Topology Toda.Riesz Toda.Modal
variable [NeZero h] {z : ℂ}

theorem block [CompleteSpace (plane h)] (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) (hz : z ∈ CyclicLimit.sheet h m)
    {R : ℂ → plane h →L[ℂ] plane h}
    (t : Resolves (rel m a ξ z) R z) (p : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ),
      (∀ x, projection R z r (projection R z r x) = projection R z r x) ∧
      Set.range (projection R z r) = {u | rel m a ξ z u 0} ∧
      FiniteDimensional ℂ (space R z r) ∧
      Module.finrank ℂ (space R z r) = Net.multiplicity m a ξ z ∧
      part R z r = 0 := by
  filter_upwards [regular_circles t p,spectral t p] with r c s
  obtain ⟨e,f,d⟩ := rank hm ha reg hz s.2.1
  refine ⟨s.1,e,f,d,LinearMap.ext fun x => ?_⟩
  have g : x.val ∈ Set.range (projection R z r) := x.property
  rw [e] at g
  change part R z r x = 0
  simpa only [pow_one] using kills c x (n := 1) ⟨0,g,rfl⟩

end Toda.Weight
