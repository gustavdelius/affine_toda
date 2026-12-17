module

public import TodaResolvent.RegularFamily
public import TodaProof.Classification
public import TodaFluctuation.CyclicIndependent

/-! The regular cyclic solutions furnish the channel data of the root-space theorem. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Toda.Regular Filter Topology

theorem channels {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}
    {I : Type*} {p : I → ℕ} (b : I → ZMod h)
    (hi : Function.Injective b) (hn : ∀ i, b i ≠ 0)
    (d : ∀ i, Data m a (b i) ξ z (p i)) :
    ∃ q, Nonempty (Spectrum.Channels (matrix m a ξ) z p q) := by
  refine ⟨fun i => (d i).q, ⟨{
    tails := fun i => (d i).tails
    classical := fun i => (d i).classical
    X := fun i => X m a (b i)
    common := fun i => (d i).common
    analytic := ?_
    order := ?_
    κ := fun i => rate m (b i) z
    pos := fun i => (d i).pos
    e := fun i => Cyclic.channel (b i)
    independent := Cyclic.independent hi hn
    incoming := ?_
    outgoing := ?_ }⟩⟩
  · intro i
    rw [← (d i).common 0]
    exact ((d i).tails 0).factor
  · intro i
    rw [← (d i).common 0]
    exact ((d i).tails 0).order
  · intro i j
    simp only [(d i).exactWave]
    exact ((d i).near.self_of_nhds.2.2 j).1
  · intro i j
    simp only [(d i).exactGrow]
    exact ((d i).near.self_of_nhds.2.2 j).2

end Toda.HalfPlane
