module

public import TodaNet.Direct
public import TodaNet.Formula

/-! The two ends of the regularized pole solution. The polynomial from
differentiation is suppressed by the gap between its two exponents. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.HalfPlane (left_U right_U right_W)
open Toda.Collision (formula)
variable {A B D : ℂ}

theorem left_W (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) (j : ZMod h) :
    Tendsto (fun x : ℝ => (A + B*x) * W m a c ξ j x) atBot (𝓝 0) := by
  have u := ((Folded.R_left (particle_positive ha hm)).const_mul A).add
    ((Folded.xR_left (particle_positive ha hm)).const_mul B)
  have v := (u.mul_const (exp ξ)).mul (left_U m a (a+c) ξ j hm ha)
  simp only [mul_zero,zero_add,zero_mul] at v
  apply v.congr'
  filter_upwards with x
  rw [W_eq _ _ _ _ reg,exp_add,Folded.R]
  ring

theorem west (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (gap : rate m b z - rate m c z = particleMass m a) (j : ZMod h) :
    Tendsto (direction (rate m c z) (formula m a b c ξ z A B D) j)
      atBot (𝓝 (channel c j)) := by
  have v : Tendsto (W m a b ξ j) atBot (𝓝 0) := by
    simpa only [sub_self] using! (left_U m a b ξ j hm ha).const_sub (channel b j)
  have t := ((left_U m a c ξ j hm ha).add
    (left_W (c := c) (A := A) (B := B) hm ha reg j)).add
    (((Folded.R_left (particle_positive ha hm)).const_mul D).mul v)
  simp only [mul_zero,add_zero] at t
  apply t.congr'
  filter_upwards with x
  rw [direction,formula,mul_add,← mul_assoc,← exp_add,neg_mul,neg_add_cancel,exp_zero,one_mul,
    Folded.R,← gap,sub_mul,exp_sub]
  rw [exp_neg,div_eq_mul_inv]
  ring

theorem east (hm : 0 < m) (ha : a ≠ 0)
    (gap : rate m b z - rate m c z = particleMass m a) (j : ZMod h) :
    Tendsto (direction (rate m b z) (formula m a b c ξ z A B D) j)
      atTop (𝓝 (D * channel b j)) := by
  have u := Folded.R_right (particle_positive ha hm)
  have v := (u.const_mul A).add ((Folded.xR_right (particle_positive ha hm)).const_mul B)
  have t := ((u.mul (right_U m a c ξ j hm ha)).add (v.mul (right_W m a c ξ j hm ha))).add
    ((right_W m a b ξ j hm ha).const_mul D)
  simp only [mul_zero,zero_add,zero_mul] at t
  apply t.congr'
  filter_upwards with x
  have g : Folded.R (-particleMass m a) x = exp (-rate m b z*x) * exp (rate m c z*x) := by
    rw [Folded.R,ofReal_neg,← gap,← exp_add]
    congr 1
    ring
  have e : exp (-rate m b z*x) * exp (rate m b z*x) = 1 := by
    rw [← exp_add,neg_mul,neg_add_cancel,exp_zero]
  rw [direction,formula,g]
  linear_combination -D * W m a b ξ j x * e

end Toda.Net
