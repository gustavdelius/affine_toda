module

public import TodaNet.Direct
public import TodaNet.CollisionCancel

/-! Non-pole incoming columns, including those routed to a slower
channel by a simultaneous pole. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

theorem plain (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (np : rate m b z ≠ Cyclic.pole m a b)
    (p : 0 < (rate m b z).re)
    {D : ℂ} (nd : D ≠ 0)
    (r : ∀ j, Tendsto (direction (rate m c z) (incoming m a b ξ z) j)
      atTop (𝓝 (D * channel c j))) :
    Nonempty (Seed (lifted m a ξ z) z 0 (rate m b z) (rate m c z) (channel b) (channel c)) := by
  have t := Physical.potential hm ha reg
  let u := incoming m a b ξ z
  have sol : op (matrix m a ξ) z u = 0 :=
    wave_sol hm ha hb reg z _ (dispersion m b z) np
  have sm (i) : Probe.Smooth (u i) := profile_smooth _ _ _ _ reg _ _ _ _
  refine direct nd p ?_ ?_ sol (fun i => (limits hm ha b ξ z i).1) r
  · intro i
    refine ⟨(sm i).1,(sm i).2,?_⟩
    have e : deriv (deriv (u i)) = fun x => applyV (matrix m a ξ) u i x - z * u i x := by
      funext x
      exact (sub_eq_zero.mp (congrFun (congrFun sol i) x)).symm
    rw [e]
    exact (continuous_finsetSum _ (fun j _ => (t.cont i j).mul (sm j).1.continuous)).sub
      ((sm i).1.continuous.const_mul z)
  · intro x
    unfold u
    rw [as_wave _ _ _ _ _ reg]
    exact Physical.reconstruct_sum _ x

theorem ordinary (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (np : rate m b z ≠ Cyclic.pole m a b)
    (p : 0 < (rate m b z).re) (nz : rate m b z ≠ Cyclic.κ m a b) :
    Nonempty (Seed (lifted m a ξ z) z 0 (rate m b z) (rate m b z) (channel b) (channel b)) :=
  plain hm ha hb reg np p (D := X m a b z) (div_ne_zero (sub_ne_zero.mpr nz) (sub_ne_zero.mpr np))
    (fun j => (limits hm ha b ξ z j).2)

theorem slow (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (hbc : b = a+c)
    (pc : rate m c z = Cyclic.pole m a c) (zb : rate m b z = Cyclic.κ m a b)
    (p : 0 < (rate m b z).re) :
    Nonempty (Seed (lifted m a ξ z) z 0 (rate m b z) (rate m c z) (channel b) (channel c)) := by
  have np : rate m b z ≠ Cyclic.pole m a b := by
    rw [zb]
    exact fun e => (Cyclic.gap_positive m a b hm ha hb).ne (ofReal_injective e.symm)
  refine plain hm ha hb reg np p (exp_ne_zero (-ξ)) ?_
  intro j
  apply ((HalfPlane.right_W m a c ξ j hm ha).const_mul (exp (-ξ))).congr'
  filter_upwards with x
  have x₀ : X m a b z = 0 := by simp [X,zb]
  have g := Collision.match_exp reg hbc pc zb j x
  have t := congrArg (fun y => exp (-ξ) * exp (-rate m c z*x) * y) g
  simp only [direction,incoming,profile,x₀,zero_mul,add_zero,one_mul]
  have l : exp (-ξ) * exp ξ = 1 := by rw [← exp_add,neg_add_cancel,exp_zero]
  have r : exp (-rate m c z*x) * exp (rate m c z*x) = 1 := by
    rw [← exp_add,neg_mul,neg_add_cancel,exp_zero]
  linear_combination -t + exp (-rate m c z*x) * exp (rate m b z*x) * U m a b ξ j x * l -
    exp (-ξ) * W m a c ξ j x * r

end Toda.Net
