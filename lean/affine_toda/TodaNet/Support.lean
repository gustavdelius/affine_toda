module

public import TodaNet.Count
public import TodaNet.PairExample
public import TodaContinuum.Energy

/-! Explicit tests on the whole sheet, including the sign and the
location of the possible eigenvalues. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.WeakDomain Submodule
open Toda.PairNet (order positive swap)
open Toda.SimpleNet (space)

theorem occurs (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hs : z ∈ sheet h m) :
    eigenvalue m a ξ z ↔ ∃ i : Particle h, z = Cyclic.energy m a i.val ∧
      0 < Cyclic.κ m a i.val ∧ (i.val = a ∨ 0 < Cyclic.signTest a i.val) := by
  rw [(classification hm ha reg hs).2.2.2.2]
  constructor
  · intro n
    by_contra no
    apply n
    refine Finset.sum_eq_zero fun i _ => ?_
    by_contra ne
    have o : order m a z i = 1 := by
      unfold PairNet.order at ne ⊢
      split
      · rfl
      · rename_i nn
        exact (ne (ite_eq_right nn)).elim
    exact no ⟨i,(PairNet.survives hm hs i).mp o⟩
  · rintro ⟨i,e⟩
    have q := (PairNet.survives hm hs i).mpr e
    have b : order m a z i ≤ ∑ j, order m a z j :=
      Finset.single_le_sum (fun j _ => Nat.zero_le _) (Finset.mem_univ i)
    omega

theorem product_test (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hs : z ∈ sheet h m) :
    eigenvalue m a ξ z ↔
      meromorphicOrderAt (fun w => ∏ i : Particle h, X m a i.val w) z ≠ 0 := by
  rw [(classification hm ha reg hs).2.2.2.2,← PairNet.product_order hm ha hs,
    ← WithTop.coe_natCast,← WithTop.coe_zero,Ne,Ne,WithTop.coe_inj]
  simp only [Int.natCast_eq_zero]

theorem discrete (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hs : z ∈ sheet h m) : ∀ᶠ w in 𝓝[≠] z, ¬ eigenvalue m a ξ w := by
  filter_upwards [PairNet.isolated m a z,
    mem_nhdsWithin_of_mem_nhds ((CyclicLimit.sheet_open h m).mem_nhds hs)] with w he hw
  exact fun e => (classification hm ha reg hw).2.2.2.2.mp e he

theorem no_nonreal (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hz : z.im ≠ 0) : ¬ eigenvalue m a ξ z :=
  fun e => (classification hm ha reg (PairNet.nonreal_sheet h m hz)).2.2.2.2.mp e
    (PairNet.nonreal_zero m a hz)

theorem a4_cancel (hm : 0 < m) (reg : ∀ j x, single m (1 : ZMod 5) ξ j x ≠ 0) :
    ¬ eigenvalue m (1 : ZMod 5) ξ (↑(5/4*m^2:ℝ)) ∧
      multiplicity m (1 : ZMod 5) ξ (↑(5/4*m^2:ℝ)) = 0 := by
  obtain ⟨_,_,n,_,e⟩ := classification hm (by decide : (1 : ZMod 5) ≠ 0) reg (PairNet.a4_sheet hm)
  exact ⟨fun p => e.mp p (PairNet.a4_zero hm),n.trans (PairNet.a4_zero hm)⟩

end Toda.Net
