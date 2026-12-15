module

public import TodaFluctuation.CyclicOrder
public import TodaFluctuation.CyclicField
public import TodaClassical.Degeneracy

/-! prp-an-zeros, part 1, for arbitrary cyclic rank. All L² statements
refer to Lebesgue measure and hold in every physical coordinate. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Complex Filter Topology MeasureTheory
open scoped Real
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h)

theorem sign_zero (hab : b ≠ a) : signTest a b = 0 ↔ 2*b.val = h := by
  have s : Real.sin (angle a - angle b) ≠ 0 := by
    have t := particle_positive (sub_ne_zero.mpr hab) (show (0:ℝ) < 1 by norm_num)
    unfold particleMass at t
    rcases wrapping a b with e|e
    · rw [show angle (b-a) = -(angle a - angle b) by linarith, Real.sin_neg] at t
      linarith
    · rw [show angle (b-a) = π - (angle a - angle b) by linarith, Real.sin_pi_sub] at t
      linarith
  rw [signTest, mul_eq_zero, or_iff_left s, threshold_iff]

theorem bound_iff (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hab : b ≠ a)
    (hk : 0 < Real.cos (angle a - angle b)) (reg : ∀ i x, tau a i m 0 ξ x 0 ≠ 0) :
    MemLp (field m a b ξ j) 2 volume ↔ 0 < signTest a b := by
  have hp : 0 < κ m a b := mul_pos (particle_positive hb hm) hk
  have nr := mul_ne_zero (exp_ne_zero (-ξ)) (channel_ne _ j (sub_ne_zero.mpr hab))
  rw [mem_iff (field_continuous m a b ξ j reg) hp nr
    (field_left m a b ξ j hm ha) (field_right m a b ξ j hm ha), gap]
  have hn : -2*m < 0 := by linarith
  rw [mul_neg_iff]
  exact ⟨fun d => (d.resolve_left (fun h => hn.not_gt h.1)).2,fun t => Or.inr ⟨hn,t⟩⟩

theorem grows (hm : 0 < m) (ha : a ≠ 0) (hab : b ≠ a) (neg : signTest a b < 0) :
    Tendsto (fun x => ‖field m a b ξ j x‖) atTop atTop ∧
    Tendsto (fun x : ℝ => (Real.exp (-pole m a (b-a)*x):ℂ) *
      field m a b ξ j x) atTop (𝓝 (exp (-ξ) * channel (b-a) j)) := by
  rw [(complementary m a b).1]
  have hq : 0 < κ m a b - particleMass m a := by
    rw [gap]
    exact mul_pos_of_neg_of_neg (by linarith) neg
  have t := field_right m a b ξ j hm ha
  exact ⟨growing hq (mul_ne_zero (exp_ne_zero _) (channel_ne _ j (sub_ne_zero.mpr hab))) t, t⟩

theorem resonance (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hab : b ≠ a)
    (reg : ∀ i x, tau a i m 0 ξ x 0 ≠ 0) (hcos : Real.cos (angle b) = 0) :
    Tendsto (field m a b ξ j) atBot (𝓝 0) ∧
    Tendsto (field m a b ξ j) atTop (𝓝 (exp (-ξ) * channel (b-a) j)) ∧
    exp (-ξ) * channel (b-a) j ≠ 0 ∧
    (∃ C : ℝ, ∀ x, ‖field m a b ξ j x‖ ≤ C) ∧
    ¬ MemLp (field m a b ξ j) 2 volume := by
  have hs : signTest a b = 0 := by rw [signTest, hcos, zero_mul]
  have hg : κ m a b - particleMass m a = 0 := by rw [gap, hs, mul_zero]
  have hp : 0 < κ m a b := by rw [sub_eq_zero.mp hg]; exact particle_positive ha hm
  have hk : 0 < Real.cos (angle a - angle b) :=
    pos_of_mul_pos_right hp (particle_positive hb hm).le
  have l := decaying ((tendsto_const_mul_atBot_of_pos hp).mpr tendsto_id)
    (field_left m a b ξ j hm ha)
  have r := field_right m a b ξ j hm ha
  simp only [hg, neg_zero, zero_mul, Real.exp_zero, ofReal_one, one_mul] at r
  refine ⟨l,r,mul_ne_zero (exp_ne_zero _) (channel_ne _ j (sub_ne_zero.mpr hab)),
    Toda.Domain.bounded (field_continuous m a b ξ j reg) l r, ?_⟩
  rw [bound_iff m a b ξ j hm ha hb hab hk reg, hs]
  exact lt_irrefl _

theorem threshold_pair (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hab : b ≠ a)
    (hcos : Real.cos (angle b) = 0) :
    b-a ≠ -(b-a) ∧
    ∀ d : ZMod h, particleMass m d = particleMass m (b-a) ↔ d = b-a ∨ d = -(b-a) := by
  refine ⟨?_,fun d => equal_mass_iff d _ hm⟩
  intro e
  have t : -b = b := (self_conjugate hb).mpr ((threshold_iff b).mp hcos)
  have c : -a = a := by
    rw [sub_eq_add_neg, neg_add, t, neg_neg] at e
    exact add_left_cancel e
  have v : b.val = a.val := by
    have i := (self_conjugate ha).mp c
    have k := (self_conjugate hb).mp t
    omega
  apply hab
  simpa only [ZMod.natCast_zmod_val] using congrArg (fun n : ℕ => (n : ZMod h)) v

end Toda.Cyclic
