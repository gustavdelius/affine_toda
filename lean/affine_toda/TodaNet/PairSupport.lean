module

public import TodaNet.PairSwap

/-! The uncancelled orders are supported on finitely many explicit
energies. On the sheet the sign test is both necessary and sufficient. -/
@[expose] public section
noncomputable section
namespace Toda.PairNet
open Toda.CyclicLimit Toda.Classical Complex
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {z : ℂ} {i : Particle h}

open Filter Topology

theorem isolated (m : ℝ) (a : ZMod h) (z : ℂ) :
    ∀ᶠ w in 𝓝[≠] z, (∑ i, order m a w i) = 0 := by
  have off (j : Particle h) : ∀ᶠ w in 𝓝[≠] z, ¬zero m a w j := by
    by_cases e : z = Cyclic.energy m a j.val
    · filter_upwards [self_mem_nhdsWithin] with w hw
      exact fun p => (show w ≠ z from hw) ((energy_of_rate (i := j) p).trans e.symm)
    filter_upwards [eventually_ne_nhdsWithin e] with w hw
    exact fun p => hw (energy_of_rate (i := j) p)
  filter_upwards [eventually_all.mpr off] with w hw
  refine Finset.sum_eq_zero fun j _ => ?_
  simp [order,hw j]

theorem survives (hm : 0 < m) (hs : z ∈ sheet h m) (i : Particle h) :
    order m a z i = 1 ↔ z = Cyclic.energy m a i.val ∧ 0 < Cyclic.κ m a i.val ∧
      (i.val = a ∨ 0 < Cyclic.signTest a i.val) := by
  have test : order m a z i = 1 ↔ zero m a z i ∧ ¬ lost m a z i := by
    unfold order
    split
    · rename_i hyes
      exact iff_of_true rfl hyes
    · rename_i hno
      exact iff_of_false (by decide) hno
  rw [test]
  constructor
  · rintro ⟨e,l⟩
    have p := positive hs i
    rw [show Regular.rate m i.val z = Cyclic.κ m a i.val from e,ofReal_re] at p
    exact ⟨energy_of_rate (i := i) e,p,or_iff_not_imp_left.mpr (kept_sign hm hs e l)⟩
  rintro ⟨e,p,t⟩
  refine ⟨rate_of_energy p e,fun l => ?_⟩
  have q := l.2
  rw [(Cyclic.complementary m a i.val).1,Cyclic.gap] at q
  rcases t with r|r
  · simp [Cyclic.signTest,r] at q
  exact (mul_neg_of_neg_of_pos (show -2*m < 0 by linarith) r).not_ge q.le

end Toda.PairNet
