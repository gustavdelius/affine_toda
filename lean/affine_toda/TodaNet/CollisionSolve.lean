module

public import TodaNet.CollisionCancel
public import TodaProof.Operator

/-! The spectral derivative of the difference is a homogeneous solution.
The vanishing of its source removes the would-be inhomogeneous term. -/
@[expose] public section
noncomputable section
namespace Toda.Collision
open Complex Filter Topology Toda.Regular Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single κ pole gap_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.Spectrum

theorem right_sol (hm : 0 < m) (ha : a ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) {w : ℂ} (np : rate m c w ≠ pole m a c)
    (nk : rate m c w ≠ κ m a c) :
    op (matrix m a ξ) w (right m a c ξ w) = 0 := by
  have s := wave_sol hm ha hc reg w _ (dispersion m c w) np
  have t := scale_sol (profile_smooth _ _ _ _ reg _ _ _) s (reciprocal m a c w)
  have u : reciprocal m a c w * ((rate m c w-κ m a c)/(rate m c w-pole m a c)) = 1 := by
    unfold reciprocal
    rw [← inv_div, inv_mul_cancel₀ (div_ne_zero (sub_ne_zero.mpr nk) (sub_ne_zero.mpr np))]
  refine (congrArg (op (matrix m a ξ) w) ?_).trans t
  funext i x
  simp only [right,Pi.smul_apply,smul_eq_mul,profile]
  linear_combination -exp (rate m c w*x) * W m a c ξ i x * u

theorem diff_sol (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (tb : ClosedAt m b z) (tc : ClosedAt m c z) :
    ∀ᶠ w in 𝓝[≠] z, op (matrix m a ξ) w (diff m a b c ξ w) = 0 := by
  filter_upwards [rate_ne tb (pole m a b),rate_ne tc (pole m a c),rate_ne tc (κ m a c)]
    with w nb np nk
  have s : ∀ i, Smooth (incoming m a b ξ w i) := profile_smooth _ _ _ _ reg _ _ _
  exact difference (profile_smooth _ _ _ _ reg _ _ _)
    (fun i => smooth_mul (smooth_const (exp ξ)) (s i))
    (right_sol hm ha hc reg np nk)
    (scale_sol s (wave_sol hm ha hb reg w _ (dispersion m b w) nb) (exp ξ))

theorem expr (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (tb : ClosedAt m b z) (tc : ClosedAt m c z)
    (pc : rate m c z = pole m a c) (zb : rate m b z = κ m a b) (i : ZMod h) :
    Expr z (fun w => diff m a b c ξ w i) := by
  have r := profile_expr m a c ξ i reg (rate_info tc).1
    (reciprocal_info hm ha hc tc pc).1 (analyticAt_const (v := (1:ℂ)))
  have l := profile_expr m a b ξ i reg (rate_info tb).1
    (analyticAt_const (v := (1:ℂ))) (X_zero hm ha hb tb zb).1
  have t := r.add ((Expr.amp (analyticAt_const (v := -exp ξ))).mul l)
  convert t using 1
  funext w x
  simp only [diff,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,Pi.add_apply,Pi.mul_apply,
    neg_mul,sub_eq_add_neg,right,incoming]

def tangent (m : ℝ) (a b c : ZMod h) (ξ z : ℂ) (i : ZMod h) (x : ℝ) :=
  deriv (fun w => diff m a b c ξ w i x) z

theorem tangent_sol (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (tb : ClosedAt m b z) (tc : ClosedAt m c z)
    (hbc : b = a+c) (pc : rate m c z = pole m a c) (zb : rate m b z = κ m a b) :
    tangent m a b c ξ z ∈ twice (ZMod h) ∧ op (matrix m a ξ) z (tangent m a b c ξ z) = 0 := by
  have v (i : ZMod h) : Vary (fun w => diff m a b c ξ w i) (tangent m a b c ξ z i) z ∧
      Continuous (deriv (deriv (tangent m a b c ξ z i))) := by
    obtain ⟨q,e,t⟩ := variation (expr hm ha hb hc reg tb tc pc zb i)
    have u := t.self_of_nhds
    have eq : tangent m a b c ξ z i = q z := funext fun x => (u.val x).deriv
    rw [eq]
    exact ⟨u,(contDiff_infty_iff_deriv.mp (contDiff_infty_iff_deriv.mp
      (spatial e z)).2).2.continuous⟩
  exact ⟨fun i => ⟨(v i).1.tangent.1,(v i).1.tangent.2,(v i).2⟩,
    derive_zero (cancel reg hbc pc zb) (fun i => (v i).1) (diff_sol hm ha hb hc reg tb tc)⟩

end Toda.Collision
