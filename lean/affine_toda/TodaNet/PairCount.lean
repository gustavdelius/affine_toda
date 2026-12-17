module

public import TodaNet.PairOrder

/-! Each cancelled zero contributes a difference of indicator functions
along the involution. Summing in the integers cancels these differences
without a subtraction of infinite orders. -/
@[expose] public section
noncomputable section
namespace Toda.PairNet
open Toda.CyclicLimit Toda.Classical Complex
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {z : ℂ} {i : Particle h}

open scoped _root_.Classical in
def offset (m : ℝ) (a : ZMod h) (z : ℂ) (i : Particle h) : ℤ :=
  if lost m a z i then 1 else 0

theorem signed (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) (i : Particle h) :
    meromorphicOrderAt (Regular.X m a i.val) z =
      ↑((order m a z i : ℤ) + (offset m a z i - offset m a z (swap m a z i))) := by
  by_cases p : pole m a z i
  · have ne := disjoint hm ha p
    have nl : ¬ lost m a z i := fun l => ne l.1
    have l := (swap_pole hm ha hs p).2
    rw [pole_order hm ha hs p]
    simp [offset,order,ne,nl,l]
  by_cases l : lost m a z i
  · have ne := disjoint hm ha (swap_lost hm ha hs l).2
    have nl : ¬ lost m a z (swap m a z i) := fun u => ne u.1
    rw [zero_order hm ha hs l.1]
    simp [offset,order,nl,l]
  rw [swap_fixed p l,sub_self,add_zero]
  by_cases e : zero m a z i
  · rw [zero_order hm ha hs e]
    simp [order,e,l]
  rw [regular_order hs e p]
  simp [order,e]

theorem sum_order (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) :
    (↑(∑ i, order m a z i) : WithTop ℤ) =
      ∑ i : Particle h, meromorphicOrderAt (Regular.X m a i.val) z := by
  let σ : Equiv.Perm (Particle h) :=
    ⟨swap m a z,swap m a z,involution hm ha hs,involution hm ha hs⟩
  have e : (∑ i, offset m a z (swap m a z i)) = ∑ i, offset m a z i :=
    Equiv.sum_comp σ (offset m a z)
  let c : ℤ →+ WithTop ℤ :=
    { toFun := fun n => ↑n, map_zero' := WithTop.coe_zero, map_add' := WithTop.coe_add }
  simp_rw [signed hm ha hs]
  change (↑(∑ i, order m a z i) : WithTop ℤ) =
    ∑ i, c ((order m a z i : ℤ) + (offset m a z i - offset m a z (swap m a z i)))
  rw [← map_sum, Finset.sum_add_distrib, Finset.sum_sub_distrib, e, sub_self, add_zero,
    ← Nat.cast_sum]
  rfl

theorem product_order (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) :
    (↑(∑ i, order m a z i) : WithTop ℤ) =
      meromorphicOrderAt (fun w => ∏ i : Particle h, Regular.X m a i.val w) z := by
  rw [meromorphicOrderAt_fun_prod (fun i _ => meromorphic a hs i)]
  exact sum_order hm ha hs

end Toda.PairNet
