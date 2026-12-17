module

public import TodaResolvent.RieszContour

/-! The graph relation shifts one contour moment to the next. Only bounded inverse maps pass through the integral, even when the original operator is unbounded. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

omit [CompleteSpace E] in
theorem pointwise (h : OnCircle G R z r) {a w : ℂ} (ha : a ∈ sphere z r)
    (hw : w ∈ sphere z r) (k : ℤ) (x : E) :
    R a ((w-z)^(k+1) • R w x - (a-z) • ((w-z)^k • R w x)) =
      (w-z)^k • R w x - (w-z)^k • R a x := by
  have g : G (R w x) (x + (w-z) • R w x) := by
    rw [h.graph w hw, add_sub_cancel_right]
  have e := (h.graph a ha _ _).mp g
  rw [add_sub_assoc, map_add] at e
  rw [zpow_add₀ (puncture h hw), zpow_one, mul_smul, smul_comm (a-z),
    ← smul_sub, map_smul, ← smul_sub, eq_sub_iff_add_eq.mpr ((add_comm _ _).trans e)]

theorem step (h : OnCircle G R z r) (k : ℤ) (hk : k ≠ -1) (x : E) :
    G (moment R z r k x) (moment R z r (k+1) x) := by
  let a := z + (r:ℂ)
  have ha : a ∈ sphere z r := by
    simp [a, abs_of_pos h.pos]
  have hi := regular h k x
  have hj := regular h (k+1) x
  have hc : CircleIntegrable (fun w => (w-z)^k • R a x) z r :=
    ((weight h k).smul continuousOn_const).circleIntegrable h.pos.le
  have hu : CircleIntegrable (fun w => (a-z) • ((w-z)^k • R w x)) z r := hi.const_smul
  have hv : (∮ w in C(z,r), R a ((w-z)^(k+1) • R w x - (a-z) • ((w-z)^k • R w x))) =
      ∮ w in C(z,r), (w-z)^k • R w x - (w-z)^k • R a x := by
    exact integral_congr h.pos.le (fun w hw => pointwise h ha hw k x)
  rw [← integrate_map (hj.fun_sub hu), integral_sub hj hu, integral_smul, integral_sub hi hc,
    circleIntegral.integral_smul_const, integral_sub_zpow_of_ne hk, zero_smul, sub_zero] at hv
  rw [h.graph a ha, moment, moment, smul_comm (a-z), ← smul_sub, map_smul, hv]

end Toda.Riesz
