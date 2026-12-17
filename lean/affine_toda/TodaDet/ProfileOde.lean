module

public import TodaDet.ProfileMatrix

/-! The scalar inhomogeneous equations in nonconstant Fourier coordinates. -/
@[expose] public section
noncomputable section
namespace Toda.ProfileDet
open Filter Topology Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Modal (mix modes change nonsingular)
open Toda.CyclicLimit (Particle first second)
open Toda.Classical (wave particleMass particle_positive)
open Toda.Cyclic (single channel)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

theorem ode (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (kr : ∀ i : Particle h, rate m i.val z = ↑(k i))
    (np : ∀ i : Particle h, rate m i.val z ≠ Cyclic.pole m a i.val) (b c : Particle h) :
    ∃ v : ℝ → ℂ, (∀ x, HasDerivAt (u m a ξ z b c) (v x) x) ∧
      ∀ x, HasDerivAt v ((k b:ℂ)^2 * u m a ξ z b c x + f m a ξ z b c x) x := by
  let w := incoming m a c.val ξ z
  let F := mix (modes h)⁻¹ w
  have t := Physical.potential hm ha reg
  have sol : op (matrix m a ξ) z w = 0 :=
    wave_sol hm ha c.property reg z _ (dispersion m c.val z) (np c)
  have sm (i) : Probe.Smooth (w i) := profile_smooth _ _ _ _ reg _ _ _ _
  have d : w ∈ twice (ZMod h) := by
    intro i
    refine ⟨(sm i).1,(sm i).2,?_⟩
    have e : deriv (deriv (w i)) = fun x => applyV (matrix m a ξ) w i x - z * w i x := by
      funext x
      exact (sub_eq_zero.mp (congrFun (congrFun sol i) x)).symm
    rw [e]
    exact (continuous_finsetSum _ (fun j _ => (t.cont i j).mul (sm j).1.continuous)).sub
      ((sm i).1.continuous.const_mul z)
  have tr : op (change (modes h)⁻¹ (modes h) (matrix m a ξ)) z F = 0 :=
    Modal.equation (Matrix.mul_nonsing_inv _ (nonsingular h)) d sol
  obtain ⟨df,dg,_⟩ := Modal.regular (modes h)⁻¹ d b.val
  refine ⟨fun x => deriv (F b.val) x / channel c.val 0,
    fun x => (df x).hasDerivAt.div_const _,fun x => ?_⟩
  apply ((dg x).hasDerivAt.div_const (channel c.val 0)).congr_deriv
  have q : deriv (deriv (F b.val)) x =
      applyV (change (modes h)⁻¹ (modes h) (matrix m a ξ)) F b.val x - z * F b.val x :=
    (sub_eq_zero.mp (congrFun (congrFun tr b.val) x)).symm
  have e := dispersion m b.val z
  rw [kr] at e
  change deriv (deriv (F b.val)) x / channel c.val 0 = _
  rw [q,sub_div,component m a ξ z b c x,mul_div_assoc]
  change _ - z * u m a ξ z b c x = _
  linear_combination u m a ξ z b c x * e

end Toda.ProfileDet
