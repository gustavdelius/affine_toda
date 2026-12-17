module

public import TodaResolvent.RieszBlock

/-! The subspace is reducing in the graph sense, and the projection is independent of the small positive contour radius. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

theorem intertwines (h : OnCircle G R z r) {x y : E} (e : G x y) :
    G (projection R z r x) (projection R z r y) := by
  have eq := recurrence h 0 e
  rw [zero_moment h, zero_add, integral_sub_zpow_of_ne (by decide : (0:ℤ) ≠ -1),
    zero_smul, smul_zero, sub_eq_zero] at eq
  rw [← zero_moment h x, eq]
  exact step h 0 (by decide) x

theorem radius (m : MeromorphicAt R z) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ r s : ℝ, 0 < r → r ≤ s → s < ε →
      projection R z s = projection R z r := by
  obtain ⟨ε,p,t⟩ := Metric.mem_nhdsWithin_iff.mp m.eventually_analyticAt
  refine ⟨ε,p,?_⟩
  intro r s hr hrs hs
  have a (w : ℂ) (hw : w ∈ closedBall z s \ ball z r) : AnalyticAt ℂ R w := by
    refine t ⟨mem_ball.mpr ((mem_closedBall.mp hw.1).trans_lt hs), ?_⟩
    intro e
    change w = z at e
    exact hw.2 (e.symm ▸ mem_ball_self hr)
  unfold projection
  congr 1
  refine circleIntegral_eq_of_differentiable_on_annulus_off_countable hr hrs
    Set.countable_empty (fun w hw => (a w hw).continuousAt.continuousWithinAt) ?_
  intro w hw
  exact (a w ⟨ball_subset_closedBall hw.1.1,fun e => hw.1.2 (ball_subset_closedBall e)⟩).differentiableAt

end Toda.Riesz
