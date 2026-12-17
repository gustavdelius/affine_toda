module

public import TodaResolvent.RegularData
public import TodaFluctuation.FoldDecay

/-! The two spatial coefficients for cyclic waves are bounded. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Toda.Classical Toda.Cyclic Toda.Probe Toda.Regular Complex Filter Topology
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h)

theorem unscaled (x : ℝ) :
    (Real.exp (-κ m a b * x) : ℂ) * field m a b ξ j x = U m a b ξ j x := by
  simp only [U, reconstruct, Pi.sub_apply, base, single, field, mode, mul_sub, ← mul_div_assoc,
    ← mul_assoc, ofReal_exp, ofReal_mul, ofReal_neg, neg_mul, ← exp_add, neg_add_cancel,
    exp_zero, one_mul]

theorem left_U (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (U m a b ξ j) atBot (𝓝 (channel b j)) := by
  simpa only [unscaled] using! (field_left m a b ξ j hm ha)

theorem right_U (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (U m a b ξ j) atTop (𝓝 0) := by
  refine decaying (l := exp (-ξ) * channel (b-a) j)
    ((tendsto_const_mul_atBot_of_neg (neg_neg_of_pos (particle_positive ha hm))).mpr tendsto_id) ?_
  apply (field_right m a b ξ j hm ha).congr'
  filter_upwards with x
  rw [← unscaled, ← mul_assoc, ← ofReal_mul, ← Real.exp_add]
  rw [show -(-particleMass m a)*x + -κ m a b*x = -(κ m a b - particleMass m a)*x by ring]

theorem continuous_U (reg : ∀ j x, single m a ξ j x ≠ 0) :
    Continuous (U m a b ξ j) := by
  have e : U m a b ξ j = fun x : ℝ => (Real.exp (-κ m a b * x):ℂ) * field m a b ξ j x :=
    funext fun x => (unscaled m a b ξ j x).symm
  rw [e]
  exact Continuous.mul (by fun_prop) (field_continuous m a b ξ j reg)

theorem bounded_U (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    ∃ C : ℝ, ∀ x, ‖U m a b ξ j x‖ ≤ C :=
  Domain.bounded (continuous_U m a b ξ j reg) (left_U m a b ξ j hm ha) (right_U m a b ξ j hm ha)

theorem bounded_W (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    ∃ C : ℝ, ∀ x, ‖W m a b ξ j x‖ ≤ C :=
  Domain.bounded (continuous_const.sub (continuous_U m a b ξ j reg))
    (tendsto_const_nhds.sub (left_U m a b ξ j hm ha))
    (tendsto_const_nhds.sub (right_U m a b ξ j hm ha))

theorem x_right_U (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (fun x : ℝ => (x:ℂ) * U m a b ξ j x) atTop (𝓝 0) := by
  have lim := (Folded.xR_right (particle_positive ha hm)).mul (field_right m a b ξ j hm ha)
  rw [zero_mul] at lim
  refine lim.congr' ?_
  filter_upwards with x
  rw [← unscaled, Folded.R, ← ofReal_mul, ← ofReal_exp, mul_assoc, ← mul_assoc _ _ (field _ _ _ _ _ _),
    ← ofReal_mul, ← Real.exp_add]
  rw [show -particleMass m a * x + -(κ m a b - particleMass m a)*x = -κ m a b*x by ring]

end Toda.HalfPlane
