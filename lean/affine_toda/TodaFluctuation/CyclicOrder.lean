module

public import TodaFluctuation.Cyclic

/-! Simple transmission zeros, compensating poles, and cancellation
within the conjugate pair at a threshold. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Complex
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h)

theorem interaction (k θ : ℂ) (hm : 0 < m) (hb : b ≠ 0)
    (e : cosh θ = I*k / particleMass m b) :
    transmission m a b k = Toda.Hirota.interaction a b θ := by
  have n : (particleMass m b:ℂ) ≠ 0 := ofReal_ne_zero.mpr (particle_positive hb hm).ne'
  simp only [transmission, Toda.Hirota.interaction, e, κ, pole, ofReal_mul, ofReal_cos,
    ofReal_add, ofReal_sub]
  rw [div_sub' n, div_sub' n, div_div_div_cancel_right₀ n]

private def lin (r : ℝ) (k : ℂ) := I*k-r
private theorem regular (r : ℝ) (k : ℂ) : AnalyticAt ℂ (lin r) k :=
  (analyticAt_const.mul analyticAt_id).sub analyticAt_const

private theorem simple (r : ℝ) :
    meromorphicOrderAt (lin r) (-I*r) = 1 := by
  have e : lin r = I • (fun z : ℂ => z - -I*r) := by
    funext z
    simp only [lin, Pi.smul_apply, smul_eq_mul, mul_sub, ← mul_assoc, mul_neg, I_mul_I]
    ring
  rw [e, meromorphicOrderAt_const_smul_eq_meromorphicOrderAt I_ne_zero,
    meromorphicOrderAt_id_sub_const]

private theorem other {r s : ℝ} (ne : r ≠ s) :
    meromorphicOrderAt (lin r) (-I*s) = 0 := by
  have h := regular r (-I*s)
  have e : lin r (-I*s) ≠ 0 := by
    rw [lin, ← mul_assoc, mul_neg, I_mul_I, neg_neg, one_mul]
    exact sub_ne_zero.mpr (fun e => ne (ofReal_injective e.symm))
  rw [h.meromorphicOrderAt_eq, h.analyticOrderAt_eq_zero.mpr e]
  simp

omit [NeZero h] in
theorem meromorphic (k : ℂ) : MeromorphicAt (transmission m a b) k :=
  (regular (κ m a b) k).meromorphicAt.div (regular (pole m a b) k).meromorphicAt

theorem orders (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) :
    meromorphicOrderAt (transmission m a b) (-I*κ m a b) = 1 ∧
    meromorphicOrderAt (transmission m a b) (-I*pole m a b) = -1 := by
  have ne := (gap_positive m a b hm ha hb).ne
  have e : transmission m a b = lin (κ m a b) / lin (pole m a b) := rfl
  rw [e, meromorphicOrderAt_div (regular _ _).meromorphicAt (regular _ _).meromorphicAt,
    meromorphicOrderAt_div (regular _ _).meromorphicAt (regular _ _).meromorphicAt,
    simple, simple, other ne, other ne.symm]
  norm_num

theorem growing_pole (hm : 0 < m) (ha : a ≠ 0) (hab : b ≠ a)
    (neg : signTest a b < 0) :
    0 < pole m a (b-a) ∧
    particleMass m (b-a)^2 - pole m a (b-a)^2 = energy m a b ∧
    meromorphicOrderAt (transmission m a (b-a)) (-I*pole m a (b-a)) = -1 := by
  refine ⟨?_,(complementary m a b).2,(orders m a _ hm ha (sub_ne_zero.mpr hab)).2⟩
  rw [(complementary m a b).1, gap]
  exact mul_pos_of_neg_of_neg (by linarith) neg

theorem threshold (hm : 0 < m) (ha : a ≠ 0) (hab : b ≠ a)
    (hcos : Real.cos (angle b) = 0) :
    energy m a b = particleMass m (b-a)^2 ∧
    meromorphicOrderAt (transmission m a (b-a)) 0 = -1 ∧
    meromorphicOrderAt (transmission m a (-(b-a))) 0 = 1 ∧
    meromorphicOrderAt (transmission m a (b-a) * transmission m a (-(b-a))) 0 = 0 := by
  have hc := sub_ne_zero.mpr hab
  have p : pole m a (b-a) = 0 := by
    rw [(complementary m a b).1, gap, signTest, hcos, zero_mul, mul_zero]
  have z : κ m a (-(b-a)) = 0 := by rw [conjugate_zero m a _ hc, p, neg_zero]
  have ho := (orders m a _ hm ha hc).2
  have hz := (orders m a _ hm ha (neg_ne_zero.mpr hc)).1
  rw [p, ofReal_zero, mul_zero] at ho
  rw [z, ofReal_zero, mul_zero] at hz
  refine ⟨?_,ho,hz,?_⟩
  · rw [← (complementary m a b).2, p]
    ring
  · rw [meromorphicOrderAt_mul (meromorphic _ _ _ _) (meromorphic _ _ _ _), ho, hz]
    norm_num

end Toda.Cyclic
