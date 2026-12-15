module

public import TodaNet.CollisionSolve
public import TodaNet.Formula
public import TodaResolvent.AnalyticCenter

/-! The normalized derivative of the cancelling columns has a nonzero
incoming coefficient in channel c and a nonzero outgoing coefficient
in channel b. -/
@[expose] public section
noncomputable section
namespace Toda.Collision
open Complex Filter Topology Toda.Regular Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single κ pole gap_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.Spectrum

theorem derivative (hm : 0 < m) (ha : a ≠ 0) (hc : c ≠ 0)
    (tc : ClosedAt m c z) (pc : rate m c z = pole m a c) (i : ZMod h) (x : ℝ) :
    HasDerivAt (fun w => right m a c ξ w i x)
      (exp (rate m c z*x) * (deriv (rate m c) z * (x * W m a c ξ i x) +
        deriv (reciprocal m a c) z * U m a c ξ i x)) z := by
  obtain ⟨u,hx,_⟩ := reciprocal_info hm ha hc tc pc
  have d := (((rate_info tc).1.differentiableAt.hasDerivAt).mul_const (x:ℂ)).cexp
  have r := (u.differentiableAt.hasDerivAt.mul_const (U m a c ξ i x)).add_const
    (1 * W m a c ξ i x)
  refine (d.mul r).congr_deriv ?_
  simp only [hx,zero_mul,zero_add,one_mul]
  ring

private theorem normalize {R S t u x E F L v w d y : ℂ} (nd : d ≠ 0)
    (e : L * F * v = E * w) :
    E * (u + (0 + ((R - S) / d) * x) * w) + ((-L * y) / d) * F * t =
      d⁻¹ * (E * (R * (x * w) + d * u) - L * (F * (S * (x * v) + y * t))) := by
  field_simp
  linear_combination S * x * e

theorem normalized (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (tb : ClosedAt m b z) (tc : ClosedAt m c z)
    (hbc : b = a+c) (pc : rate m c z = pole m a c) (zb : rate m b z = κ m a b) :
    formula m a b c ξ z 0
      ((deriv (rate m c) z - deriv (rate m b) z) / deriv (reciprocal m a c) z)
      ((-exp ξ * deriv (Regular.X m a b) z) / deriv (reciprocal m a c) z) =
      (deriv (reciprocal m a c) z)⁻¹ • tangent m a b c ξ z := by
  funext i x
  have d := (derivative (ξ := ξ) hm ha hc tc pc i x).fun_sub
    ((in_derivative (ξ := ξ) hm ha hb tb zb i x).const_mul (exp ξ))
  simp only [formula,Pi.smul_apply,smul_eq_mul,tangent,diff,Pi.sub_apply]
  rw [d.deriv]
  exact normalize (reciprocal_info hm ha hc tc pc).2.2 (match_exp reg hbc pc zb i x)

theorem solution (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (hbc : b = a+c)
    (pc : rate m c z = pole m a c) (zb : rate m b z = κ m a b)
    (cp : 0 < (rate m c z).re) (bp : 0 < (rate m b z).re) :
    ∃ A B D : ℂ, D ≠ 0 ∧ formula m a b c ξ z A B D ∈ twice (ZMod h) ∧
      op (matrix m a ξ) z (formula m a b c ξ z A B D) = 0 := by
  have tb : ClosedAt m b z := by
    rw [zb,ofReal_re] at bp
    exact ⟨_,bp,by rw [← zb,dispersion]⟩
  have tc : ClosedAt m c z := by
    rw [pc,ofReal_re] at cp
    exact ⟨_,cp,by rw [← pc,dispersion]⟩
  obtain ⟨r,s⟩ := tangent_sol hm ha hb hc reg tb tc hbc pc zb
  refine ⟨0, (deriv (rate m c) z - deriv (rate m b) z) / deriv (reciprocal m a c) z,
    (-exp ξ * deriv (Regular.X m a b) z) / deriv (reciprocal m a c) z, ?_, ?_⟩
  · exact div_ne_zero (mul_ne_zero (neg_ne_zero.mpr (exp_ne_zero ξ))
      (X_zero hm ha hb tb zb).2.2.1) (reciprocal_info hm ha hc tc pc).2.2
  · rw [normalized hm ha hb hc reg tb tc hbc pc zb]
    exact ⟨(twice _).smul_mem _ r,scale_sol (fun i => ⟨(r i).1,(r i).2.1⟩) s _⟩

end Toda.Collision
