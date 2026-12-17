module

public import TodaSheet.Inverse
public import TodaSheet.Kernel
public import TodaSheet.Green
public import TodaSheet.WeightFactors
public import TodaSheet.WeightRange
public import TodaSheet.ModeUnique
public import TodaDet.Identity

/-! Realize the physical inverse and the weighted Fredholm operator
as the two sides of the same bounded factorization. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.FreeMode (project assemble)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem family :
    letI := finite hm ha
    ∃ (L : State (ZMod h) →L[ℂ] Aux m a) (B : Aux m a →L[ℂ] State (ZMod h)), (∀ g, B g ∈ plane h) ∧ ∀ z (hz : z ∈ sheet h m), ∃ (S : State (ZMod h) →L[ℂ] State (ZMod h)),
      Free m a ξ z L B S ∧ L.comp (S.comp B) =
        Minor.operator (CyclicLimit.measure m a) (good hm ha reg hz) := by
  have := finite hm ha
  obtain ⟨L,B,l,b⟩ := Weight.maps hm ha reg
  refine ⟨L,B,Weight.range_plane b,fun z hz => ?_⟩
  choose R r s using fun c : Particle h => Kernel11.solve (PairNet.positive hz c)
  refine ⟨assemble R,⟨Weight.factors l b,FreeMode.physical R,?_⟩,
    composition b l hm ha reg hz R r⟩
  intro u f hf
  have g := FreeMode.solve s hf
  exact ⟨fun t => sub_eq_zero.mp (FreeMode.free_unique (FreeMode.diff g t)),fun e => e ▸ g⟩

theorem realize (hz : z ∈ sheet h m) :
    letI := finite hm ha
    ∃ (L : State (ZMod h) →L[ℂ] Aux m a) (B : Aux m a →L[ℂ] State (ZMod h))
      (S : State (ZMod h) →L[ℂ] State (ZMod h)),
      Free m a ξ z L B S ∧ (∀ g, B g ∈ plane h) ∧ L.comp (S.comp B) =
        Minor.operator (CyclicLimit.measure m a) (good hm ha reg hz) := by
  have := finite hm ha
  obtain ⟨L,B,p,T⟩ := family hm ha reg
  obtain ⟨S,D,q⟩ := T z hz
  exact ⟨L,B,S,D,p,q⟩

theorem birman (hz : z ∈ sheet h m) :
    letI := finite hm ha
    Net.eigenvalue m a ξ z ↔ ∃ t, t ≠ 0 ∧
      (1 + Minor.operator (CyclicLimit.measure m a) (good hm ha reg hz)) t = 0 := by
  have := finite hm ha
  obtain ⟨L,B,S,D,_,q⟩ := realize hm ha reg hz
  rw [← q]
  exact D.eigen

theorem inverse (hz : z ∈ sheet h m) :
    letI := finite hm ha
    z ∈ Net.resolventSet m a ξ ↔ IsUnit (1 + Minor.operator (CyclicLimit.measure m a)
      (good hm ha reg hz)) := by
  have := finite hm ha
  obtain ⟨L,B,S,D,_,q⟩ := realize hm ha reg hz
  refine ⟨fun r => Det.invertible hm ha reg hz (fun e => Net.spectral e r),fun t => ?_⟩
  rw [← q] at t
  exact D.unit t

theorem resolvent (hz : z ∈ sheet h m) :
    z ∈ Net.resolventSet m a ξ ↔ determinant m a ξ z ≠ 0 := by
  rw [inverse hm ha reg hz]
  have := finite hm ha
  exact ⟨fun u e => Net.spectral ((Det.vanish hm ha reg hz).mp e) ((inverse hm ha reg hz).mpr u),
    CyclicLimit.invertible hm ha reg hz⟩

end Toda.Sheet
