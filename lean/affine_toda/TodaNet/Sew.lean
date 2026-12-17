module

public import TodaNet.Bound
public import TodaNet.Scatter
public import TodaNet.Fast
public import TodaNet.PairSupport

/-! Assign exactly one independent left solution to each nonconstant
Fourier mode. Only the unpaired zeros have square-integrable heads. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.PairNet (order zero lost pole positive swap survives)
variable {i : Particle h}

theorem genuine (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (one : order m a z i = 1) :
    Nonempty (Data m a i.val ξ z 1) := by
  obtain ⟨e,p,sg⟩ := (survives hm hs i).mp one
  rw [e]
  by_cases h : i.val = a
  · rw [h,show Cyclic.energy m a a = 0 by simp [Cyclic.energy,Cyclic.κ],ofReal_zero]
    exact Regular.translation hm ha reg
  exact Regular.bound hm ha i.property h p (sg.resolve_left h) reg

theorem put (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (i : Particle h) :
    ∃ d : Seed (lifted m a ξ z) z (order m a z i) (rate m i.val z)
        (rate m (swap m a z i).val z) (channel i.val) (channel (swap m a z i).val),
      order m a z i = 1 → d.u = incoming m a i.val ξ z := by
  by_cases p : pole m a z i
  · obtain ⟨e,l⟩ := PairNet.swap_pole hm ha hs p
    have q : order m a z i = 0 := by simp [PairNet.order,PairNet.disjoint hm ha p]
    rw [q]
    obtain ⟨d⟩ := fast hm ha (swap m a z i).property i.property reg e p l.1
      (positive hs i) (positive hs _)
    exact ⟨d,by simp⟩
  by_cases l : lost m a z i
  · obtain ⟨e,t⟩ := PairNet.swap_lost hm ha hs l
    have q : order m a z i = 0 := by simp [PairNet.order,l]
    have eq : i.val = a + (swap m a z i).val := by rw [e,add_comm,sub_add_cancel]
    rw [q]
    obtain ⟨d⟩ := slow hm ha i.property reg eq t l.1 (positive hs i)
    exact ⟨d,by simp⟩
  rw [PairNet.swap_fixed p l]
  by_cases g : zero m a z i
  · have q : order m a z i = 1 := by simp [PairNet.order,g,l]
    rw [q]
    obtain ⟨w⟩ := genuine hm ha hs reg q
    obtain ⟨d,t⟩ := retained reg w
    exact ⟨d,fun _ => t⟩
  have q : order m a z i = 0 := by simp [PairNet.order,g]
  rw [q]
  obtain ⟨d⟩ := ordinary hm ha i.property reg p (positive hs i) g
  exact ⟨d,by simp⟩

end Toda.Net
