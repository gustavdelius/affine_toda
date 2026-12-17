module

public import TodaNet.Spectrum
public import TodaNet.EdgePacket
public import TodaNet.PairResidual
public import TodaNet.PacketResult

/-! The continuum ray belongs to the physical spectrum. Compactly
supported plane waves have unbounded norm with bounded residual. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

theorem continuum (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hb : b ≠ 0) (k : ℝ) : ↑(particleMass m b ^ 2 + k ^ 2 : ℝ) ∈ spectrum m a ξ := by
  intro inv
  obtain ⟨N,p,est⟩ := resolvent_bound inv
  obtain ⟨B,bnd⟩ := TestNet.residual hm ha reg b
  obtain ⟨C,pack⟩ := Packet.packets k
  obtain ⟨f,cf,_,bf,_,_,l,g,lo,hi⟩ := pack (N*(B+C)+1)
  obtain ⟨u,r,q,s,t⟩ := SimpleNet.packet hm ha hb reg k f cf l g (bnd f cf.continuous bf)
  have e := ((lo.trans s).trans (est u r q)).trans
    (mul_le_mul_of_nonneg_left (t.trans (by gcongr : B + ‖g.toLp _‖ ≤ B + C)) p)
  exact (lt_add_one _).not_ge e

theorem ray (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (E : ℝ) (he : particleMass m (1 : ZMod h) ^ 2 ≤ E) : ↑E ∈ spectrum m a ξ := by
  have : Fact (1 < h) := ⟨SimpleNet.two_le ha⟩
  have q := continuum hm ha reg (one_ne_zero : (1 : ZMod h) ≠ 0)
    (Real.sqrt (E - particleMass m (1 : ZMod h) ^ 2))
  rwa [Real.sq_sqrt (sub_nonneg.mpr he),add_comm,sub_add_cancel] at q

theorem off_ray (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (s : isolated m a ξ z) : z ∈ sheet h m := by
  rw [SimpleNet.sheet_iff hm (SimpleNet.two_le ha)]
  by_contra! e
  exact cut_limit (ray hm ha reg) e.1 e.2 s

end Toda.Net
