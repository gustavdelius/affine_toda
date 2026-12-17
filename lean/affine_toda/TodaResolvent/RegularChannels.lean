module

public import TodaResolvent.RegularBound
public import TodaResolvent.AnalyticChannels

/-! A single exclusion of physical pole energies, including the endpoint,
suffices for all nontrivial closed cyclic species at once. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole gap_positive signTest energy)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

open Toda.Classical (particleMass)

def Clear (m : ℝ) (a : ZMod h) (z : ℂ) : Prop :=
  ∀ c : ZMod h, c ≠ 0 → 0 ≤ pole m a c →
    z ≠ ((particleMass m c ^ 2 - pole m a c ^ 2 : ℝ) : ℂ)

def order (m : ℝ) (a b : ZMod h) (z : ℂ) : ℕ :=
  if rate m b z = κ m a b then 1 else 0

theorem regular (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (clear : Clear m a z) (t : ClosedAt m b z) :
    Nonempty (Data m a b ξ z (order m a b z)) := by
  have pos := (rate_info t).2.1
  unfold order
  split
  · rename_i hk
    rw [hk,ofReal_re] at pos
    have ez : z = energy m a b := by
      rw [← dispersion m b z,hk,energy,ofReal_sub,ofReal_pow,ofReal_pow]
    rw [ez]
    by_cases hab : b = a
    · subst b
      rw [show energy m a a = 0 by simp [energy,κ]]
      exact translation hm ha reg
    · have pn : pole m a (b-a) < 0 := by
        by_contra! hn
        apply clear _ (sub_ne_zero.mpr hab) hn
        rw [(Cyclic.complementary m a b).2,ez]
      rw [(Cyclic.complementary m a b).1,Cyclic.gap] at pn
      exact bound hm ha hb hab pos (by nlinarith) reg
  · rename_i nk
    refine ordinary hm ha hb reg t ?_ nk
    intro np
    rw [np,ofReal_re] at pos
    apply clear _ hb pos.le
    rw [← dispersion m b z,np,ofReal_sub,ofReal_pow,ofReal_pow]

theorem simultaneous {I : Type*} (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (clear : Clear m a z)
    (b : I → ZMod h) (hi : Function.Injective b) (hn : ∀ i, b i ≠ 0)
    (hc : ∀ i, ClosedAt m (b i) z) :
    ∃ q, Nonempty (Spectrum.Channels (matrix m a ξ) z (fun i => order m a (b i) z) q) :=
  HalfPlane.channels b hi hn (fun i => Classical.choice (regular hm ha (hn i) reg clear (hc i)))

end Toda.Regular
