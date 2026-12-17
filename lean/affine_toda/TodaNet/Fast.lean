module

public import TodaNet.Limits
public import TodaNet.CollisionWave

/-! The independent incoming pole column grows in the channel of
its cancelled zero. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

theorem sum_W (m : ℝ) (a b : ZMod h) (ξ : ℂ) (x : ℝ) :
    ∑ i, W m a b ξ i x = 0 := by
  have t : ∑ i, channel b i = 0 :=
    Physical.reconstruct_sum (fun i _ => Toda.Classical.wave b i) x
  simp only [W,Finset.sum_sub_distrib,t,U,Physical.reconstruct_sum,sub_zero]

theorem fast (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (hbc : b = a+c)
    (pc : rate m c z = Cyclic.pole m a c) (zb : rate m b z = Cyclic.κ m a b)
    (cp : 0 < (rate m c z).re) (bp : 0 < (rate m b z).re) :
    Nonempty (Seed (lifted m a ξ z) z 0 (rate m c z) (rate m b z) (channel c) (channel b)) := by
  obtain ⟨A,B,D,d,s,e⟩ := Collision.solution hm ha hb hc reg hbc pc zb cp bp
  have gap : rate m b z - rate m c z = particleMass m a := by
    have t := (Cyclic.complementary m a b).1
    rw [show b-a = c by rw [hbc,add_sub_cancel_left]] at t
    rw [pc,zb,t,ofReal_sub,sub_sub_cancel]
  refine direct d cp s ?_ e (west hm ha reg gap) (east hm ha gap)
  intro x
  simp only [Collision.formula,Finset.sum_add_distrib,← Finset.mul_sum,sum_W,U,
    Physical.reconstruct_sum,mul_zero,add_zero]

end Toda.Net
