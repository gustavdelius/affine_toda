module

public import TodaNet.PairSwap

/-! The scalar orders use the energy coordinate on the physical sheet. -/
@[expose] public section
noncomputable section
namespace Toda.PairNet
open Toda.CyclicLimit Toda.Classical Complex
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {z : ℂ} {i : Particle h}

omit [NeZero h] in
theorem analytic (hs : z ∈ sheet h m) (i : Particle h) :
    AnalyticAt ℂ (Regular.rate m i.val) z :=
  (analyticAt_const.sub analyticAt_id).cpow analyticAt_const (Set.mem_iInter.mp hs i)

omit [NeZero h] in
theorem meromorphic (a : ZMod h) (hs : z ∈ sheet h m) (i : Particle h) :
    MeromorphicAt (Regular.X m a i.val) z :=
  ((analytic hs i).sub analyticAt_const).meromorphicAt.div
    ((analytic hs i).sub analyticAt_const).meromorphicAt

omit [NeZero h] in
theorem x_eq (m : ℝ) (a b : ZMod h) :
    Regular.X m a b = Cyclic.energyFactor m a b := by
  funext w
  simp only [Regular.X,Cyclic.energyFactor,Cyclic.transmission,Regular.rate,
    ← mul_assoc,mul_neg,I_mul_I,neg_neg,one_mul]

theorem zero_order (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) (e : zero m a z i) :
    meromorphicOrderAt (Regular.X m a i.val) z = 1 := by
  have p := positive hs i
  unfold zero at e
  rw [e,ofReal_re] at p
  rw [x_eq,energy_of_rate (i := i) e,ofReal_sub,ofReal_pow,ofReal_pow,
    Cyclic.energy_order _ _ _ _ p]
  exact (Cyclic.orders m a i.val hm ha i.property).1

theorem pole_order (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m) (e : pole m a z i) :
    meromorphicOrderAt (Regular.X m a i.val) z = -1 := by
  have p := positive hs i
  unfold pole at e
  rw [e,ofReal_re] at p
  rw [x_eq,energy_of_rate (i := i) e,ofReal_sub,ofReal_pow,ofReal_pow,
    Cyclic.energy_order _ _ _ _ p]
  exact (Cyclic.orders m a i.val hm ha i.property).2

omit [NeZero h] in
theorem regular_order (hs : z ∈ sheet h m) (e : ¬ zero m a z i) (p : ¬ pole m a z i) :
    meromorphicOrderAt (Regular.X m a i.val) z = 0 := by
  have n : Regular.rate m i.val z - Cyclic.κ m a i.val ≠ 0 := sub_ne_zero.mpr e
  have d : Regular.rate m i.val z - Cyclic.pole m a i.val ≠ 0 := sub_ne_zero.mpr p
  have r : AnalyticAt ℂ (Regular.X m a i.val) z :=
    ((analytic hs i).sub analyticAt_const).div ((analytic hs i).sub analyticAt_const) d
  have v : Regular.X m a i.val z ≠ 0 := div_ne_zero n d
  rw [r.meromorphicOrderAt_eq,r.analyticOrderAt_eq_zero.mpr v]
  simp

end Toda.PairNet
