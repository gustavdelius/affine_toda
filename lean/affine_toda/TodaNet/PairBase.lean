module

public import TodaContinuum.Limit
public import TodaResolvent.RegularShape

/-! On the common physical sheet, a growing zero and its complementary
pole exchange their right asymptotic channels. -/
@[expose] public section
noncomputable section
namespace Toda.PairNet
open Toda.CyclicLimit Toda.Classical Complex
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {z : ℂ} {i : Particle h}

def zero (m : ℝ) (a : ZMod h) (z : ℂ) (i : Particle h) : Prop :=
  Regular.rate m i.val z = Cyclic.κ m a i.val

def pole (m : ℝ) (a : ZMod h) (z : ℂ) (i : Particle h) : Prop :=
  Regular.rate m i.val z = Cyclic.pole m a i.val

def lost (m : ℝ) (a : ZMod h) (z : ℂ) (i : Particle h) : Prop :=
  zero m a z i ∧ 0 < Cyclic.pole m a (i.val - a)

open scoped _root_.Classical in
def order (m : ℝ) (a : ZMod h) (z : ℂ) (i : Particle h) : ℕ :=
  if zero m a z i ∧ ¬ lost m a z i then 1 else 0

open scoped _root_.Classical in
def swap (m : ℝ) (a : ZMod h) (z : ℂ) (i : Particle h) : Particle h :=
  if pole m a z i then
    if e : a + i.val ≠ 0 then ⟨a + i.val,e⟩ else i
  else if lost m a z i then
    if e : i.val - a ≠ 0 then ⟨i.val - a,e⟩ else i
  else i

omit [NeZero h] in
theorem swap_fixed (p : ¬ pole m a z i) (l : ¬ lost m a z i) :
    swap m a z i = i := by
  rw [swap,ite_eq_right p,ite_eq_right l]

theorem disjoint (hm : 0 < m) (ha : a ≠ 0) (p : pole m a z i) : ¬ zero m a z i := by
  intro e
  exact (Cyclic.gap_positive m a i.val hm ha i.property).ne (ofReal_injective (p.symm.trans e))

omit [NeZero h] in
theorem positive (hs : z ∈ sheet h m) (i : Particle h) : 0 < (Regular.rate m i.val z).re :=
  Physical.rate_pos (Set.mem_iInter.mp hs i)

end Toda.PairNet
