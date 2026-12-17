module

public import TodaFluctuation.Cyclic
public import TodaFluctuation.CyclicDecay

/-! The cyclic fluctuation at a transmission zero. Compute both tails
before testing square integrability. The root sum is essential because
a common coefficient of the affine simple roots cancels. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Complex ZMod AddChar Filter Topology MeasureTheory
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h)

def mode (x : ℝ) :=
  exp ((κ m a b : ℂ)*x) * wave b j / tau a j m 0 ξ x 0

def field (x : ℝ) := mode m a b ξ j x - mode m a b ξ (j-1) x

def channel := wave b j - wave b (j-1)

theorem physical (x : ℝ) :
    (∑ i : ZMod h, mode m a b ξ i x • (root i : ZMod h → ℂ)) j = field m a b ξ j x := by
  have e (i : ZMod h) : j = i+1 ↔ j-1 = i := (sub_eq_iff_eq_add).symm
  simp [root, Finset.sum_apply, Pi.single_apply, e, mul_sub, Finset.sum_sub_distrib, field]

theorem channel_ne (hb : b ≠ 0) : channel b j ≠ 0 := by
  unfold channel wave
  rw [sub_ne_zero, Ne, injective_stdAddChar.eq_iff, mul_sub, mul_one]
  intro e
  apply hb
  exact sub_eq_self.mp e.symm

private theorem tau_static (x : ℝ) : tau a j m 0 ξ x 0 =
    1 + wave a j * exp ξ * (Real.exp (particleMass m a*x):ℂ) := by
  simp only [tau, pulse, cosh_zero, mul_one, ofReal_zero, zero_mul, sub_zero,
    Complex.exp_add, ofReal_exp, ofReal_mul]
  ring

private theorem vanishing {c : ℝ} {L : Filter ℝ} (t : Tendsto (fun x : ℝ => c*x) L atBot) :
    Tendsto (fun x : ℝ => (Real.exp (c*x):ℂ)) L (𝓝 0) := by
  rw [← ofReal_zero]
  exact tendsto_ofReal_iff.mpr (Real.tendsto_exp_atBot.comp t)

theorem mode_left (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (fun x : ℝ => (Real.exp (-κ m a b*x):ℂ) * mode m a b ξ j x)
      atBot (𝓝 (wave b j)) := by
  have u : Tendsto (fun x : ℝ => particleMass m a*x) atBot atBot :=
    (tendsto_const_mul_atBot_of_pos (particle_positive ha hm)).mpr tendsto_id
  have t : Tendsto (fun x => tau a j m 0 ξ x 0) atBot (𝓝 1) := by
    simp_rw [tau_static]
    simpa only [mul_zero, add_zero] using
      (((vanishing u).const_mul (wave a j * exp ξ)).const_add 1)
  have v : Tendsto (fun x => wave b j / tau a j m 0 ξ x 0) atBot (𝓝 (wave b j)) := by
    simpa only [div_one] using!
      ((tendsto_const_nhds (x := wave b j)).div t (by norm_num))
  apply v.congr'
  filter_upwards with x
  rw [mode, ← mul_div_assoc, ← mul_assoc, ofReal_exp, ofReal_mul, ofReal_neg, neg_mul,
    ← Complex.exp_add, neg_add_cancel, exp_zero, one_mul]

private theorem rescaled (x : ℝ) :
    (Real.exp (-(κ m a b - particleMass m a)*x):ℂ) * mode m a b ξ j x =
      wave b j / ((Real.exp (-particleMass m a*x):ℂ) + wave a j * exp ξ) := by
  let t := (Real.exp (particleMass m a*x):ℂ)
  have n : t ≠ 0 := ofReal_ne_zero.mpr (Real.exp_pos _).ne'
  have u : (Real.exp (-(κ m a b - particleMass m a)*x):ℂ) * exp ((κ m a b:ℂ)*x) = t := by
    unfold t
    rw [ofReal_exp, ofReal_exp, ← Complex.exp_add]
    push_cast
    congr 1
    ring
  rw [mode, ← mul_div_assoc, ← mul_assoc, u, tau_static, neg_mul, Real.exp_neg, ofReal_inv]
  change t * wave b j / (1 + wave a j * exp ξ * t) = wave b j / (t⁻¹ + wave a j * exp ξ)
  conv_rhs => rw [← mul_div_mul_left _ _ n, mul_add, mul_inv_cancel₀ n, mul_comm t (wave a j * exp ξ)]

theorem mode_right (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (fun x : ℝ => (Real.exp (-(κ m a b - particleMass m a)*x):ℂ) *
      mode m a b ξ j x) atTop (𝓝 (exp (-ξ) * wave (b-a) j)) := by
  have u : Tendsto (fun x : ℝ => -particleMass m a*x) atTop atBot :=
    (tendsto_const_mul_atBot_of_neg (neg_neg_of_pos (particle_positive ha hm))).mpr tendsto_id
  have n : wave a j * exp ξ ≠ 0 := mul_ne_zero (phase_ne _) (exp_ne_zero _)
  have t : Tendsto (fun x : ℝ => (Real.exp (-particleMass m a*x):ℂ) + wave a j * exp ξ)
      atTop (𝓝 (wave a j * exp ξ)) := by
    simpa only [zero_add] using (vanishing u).add_const (wave a j * exp ξ)
  have e : exp (-ξ) * wave (b-a) j = wave b j / (wave a j * exp ξ) := by
    simp only [wave, sub_eq_add_neg, add_mul, neg_mul, map_add_eq_mul, map_neg_eq_inv,
      div_eq_mul_inv, mul_inv_rev, exp_neg]
    ring
  simp_rw [rescaled, e]
  exact tendsto_const_nhds.div t n

theorem field_left (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (fun x : ℝ => (Real.exp (-κ m a b*x):ℂ) * field m a b ξ j x)
      atBot (𝓝 (channel b j)) := by
  simp_rw [field, mul_sub]
  exact (mode_left m a b ξ j hm ha).sub (mode_left m a b ξ (j-1) hm ha)

theorem field_right (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (fun x : ℝ => (Real.exp (-(κ m a b - particleMass m a)*x):ℂ) *
      field m a b ξ j x) atTop (𝓝 (exp (-ξ) * channel (b-a) j)) := by
  simp_rw [field, channel, mul_sub]
  exact (mode_right m a b ξ j hm ha).sub (mode_right m a b ξ (j-1) hm ha)

theorem field_continuous (reg : ∀ i x, tau a i m 0 ξ x 0 ≠ 0) :
    Continuous (field m a b ξ j) := by
  have c (i : ZMod h) : Continuous (mode m a b ξ i) := by
    unfold mode
    exact Continuous.div (by fun_prop) (by unfold tau pulse; fun_prop) (reg i)
  exact (c j).sub (c (j-1))

end Toda.Cyclic
