module

public import TodaDet.Data

/-! Exponential tails of the two pieces of each incoming wave. -/
@[expose] public section
noncomputable section
namespace Toda.ProfileDet
open Filter Topology Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Modal (mix modes change nonsingular)
open Toda.CyclicLimit (Particle first second)
open Toda.Classical (wave particleMass particle_positive)
open Toda.Cyclic (single channel)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

open Toda.HalfPlane (left_U right_W)

theorem shift_left (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    {d : ℝ} (lo : -particleMass m a < d) (c j : ZMod h) :
    Tendsto (fun x : ℝ => exp ((d:ℂ)*x) * W m a c ξ j x) atBot (𝓝 0) := by
  have p : 0 < d + particleMass m a := by linarith
  have t := ((Folded.R_left p).mul_const (exp ξ)).mul (left_U m a (a+c) ξ j hm ha)
  rw [zero_mul,zero_mul] at t
  apply t.congr'
  filter_upwards with x
  rw [Folded.R,W_eq _ _ _ _ reg,← mul_assoc,← exp_add,← exp_add]
  congr 2
  rw [ofReal_add]
  ring

theorem shift_right (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    {d : ℝ} (hi : d < particleMass m a) (c j : ZMod h) :
    Tendsto (fun x : ℝ => exp ((d:ℂ)*x) * U m a c ξ j x) atTop (𝓝 0) := by
  have t := ((Folded.R_right (sub_pos.mpr hi)).mul_const (exp (-ξ))).mul
    (right_W m a (c-a) ξ j hm ha)
  rw [zero_mul,zero_mul] at t
  apply t.congr'
  filter_upwards with x
  rw [Folded.R,W_eq _ _ _ _ reg,add_sub_cancel,← mul_assoc,← exp_add,← exp_add]
  congr 2
  rw [ofReal_neg,ofReal_sub]
  ring

theorem tails (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    {d : ℝ} (gap : |d| < particleMass m a) (c j : ZMod h) (r : ℂ) :
    Tendsto (fun x : ℝ => exp ((d:ℂ)*x) *
      (U m a c ξ j x + r * W m a c ξ j x - 1 * channel c j)) atBot (𝓝 0) ∧
    Tendsto (fun x : ℝ => exp ((d:ℂ)*x) *
      (U m a c ξ j x + r * W m a c ξ j x - r * channel c j)) atTop (𝓝 0) := by
  obtain ⟨lo,hi⟩ := abs_lt.mp gap
  constructor
  · have t := (shift_left hm ha reg lo c j).const_mul (r-1)
    rw [mul_zero] at t
    apply t.congr'
    filter_upwards with x
    unfold W
    ring
  · have t := (shift_right hm ha reg hi c j).const_mul (1-r)
    rw [mul_zero] at t
    apply t.congr'
    filter_upwards with x
    unfold W
    ring

end Toda.ProfileDet
