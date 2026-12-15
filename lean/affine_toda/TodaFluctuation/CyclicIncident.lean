module

public import TodaFluctuation.CyclicBridge
public import TodaFluctuation.Matrix

/-! The physical cyclic wave solves the linearized equation and has
the transmission factor X in both the root and ambient coordinates. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Toda.Probe Toda.Domain Filter Topology Complex ZMod AddChar
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ k : ℂ)

theorem scattering_op (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, tau a j m 0 ξ x 0 ≠ 0) (off : I*k ≠ pole m a b) :
    op (V m (single m a ξ)) ((particleMass m b:ℂ)^2 + k^2)
      (reconstruct (scattering m a b ξ k)) = 0 := by
  have v := homogeneous (scattering_solution m a b ξ k hm ha hb reg off)
  rwa [mul_pow, I_sq, neg_one_mul, sub_neg_eq_add] at v

theorem field_op (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, tau a j m 0 ξ x 0 ≠ 0) :
    op (V m (single m a ξ)) (energy m a b) (field m a b ξ) = 0 :=
  homogeneous (zero_solution m a b ξ hm ha hb reg)

theorem scattering_limits (j : ZMod h) (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ i x, tau a i m 0 ξ x 0 ≠ 0) :
    Tendsto (fun x : ℝ => exp (-(I*k)*x) * scattering m a b ξ k j x)
      atBot (𝓝 (wave b j)) ∧
    Tendsto (fun x : ℝ => exp (-(I*k)*x) * scattering m a b ξ k j x)
      atTop (𝓝 (transmission m a b k * wave b j)) := by
  let w := fun x : ℝ => (Real.exp (-κ m a b*x):ℂ) * mode m a b ξ j x
  let X := transmission m a b k
  have e : (fun x : ℝ => exp (-(I*k)*x) * scattering m a b ξ k j x) =
      (fun x => X * wave b j + (1-X)*w x) := by
    funext x
    have t : wave (a+b) j = wave a j * wave b j := by simp only [wave, add_mul, map_add_eq_mul]
    have n := reg j x
    have p : w x = wave b j / tau a j m 0 ξ x 0 := by
      unfold w
      rw [mode, ← mul_div_assoc, ← mul_assoc, ofReal_exp, ofReal_mul, ofReal_neg, neg_mul,
        ← Complex.exp_add, neg_add_cancel, exp_zero, one_mul]
    rw [p, scattering, ← mul_div_assoc, ← mul_assoc, neg_mul, ← Complex.exp_add,
      neg_add_cancel, exp_zero, one_mul, single, t]
    unfold X
    field_simp
    unfold tau
    ring
  have l : Tendsto w atBot (𝓝 (wave b j)) := mode_left m a b ξ j hm ha
  have r : Tendsto w atTop (𝓝 0) := by
    have hp := particle_positive ha hm
    refine decaying (l := exp (-ξ) * wave (b-a) j)
      ((tendsto_const_mul_atBot_of_neg (neg_neg_of_pos hp)).mpr tendsto_id) ?_
    apply (mode_right m a b ξ j hm ha).congr'
    filter_upwards with x
    unfold w
    rw [← mul_assoc, ← ofReal_mul, ← Real.exp_add]
    rw [show -(-particleMass m a)*x + -κ m a b*x = -(κ m a b - particleMass m a)*x by ring]
  rw [e]
  constructor
  · have p : X * wave b j + (1-X)*wave b j = wave b j := by ring
    simpa only [p] using! ((l.const_mul (1-X)).const_add (X * wave b j))
  · simpa only [mul_zero, add_zero] using! ((r.const_mul (1-X)).const_add (X * wave b j))

theorem physical_limits (j : ZMod h) (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ i x, tau a i m 0 ξ x 0 ≠ 0) :
    Tendsto (fun x : ℝ => exp (-(I*k)*x) * reconstruct (scattering m a b ξ k) j x)
      atBot (𝓝 (channel b j)) ∧
    Tendsto (fun x : ℝ => exp (-(I*k)*x) * reconstruct (scattering m a b ξ k) j x)
      atTop (𝓝 (transmission m a b k * channel b j)) := by
  have i := scattering_limits m a b ξ k j hm ha reg
  have t := scattering_limits m a b ξ k (j-1) hm ha reg
  simp only [reconstruct, Pi.sub_apply, channel, mul_sub]
  exact ⟨i.1.sub t.1, i.2.sub t.2⟩

end Toda.Cyclic
