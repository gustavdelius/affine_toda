import CompactLevels
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {T : H →L[ℂ] H} {z : ℂ} {b : ℝ}

theorem outer_circle (hc : IsCompactOperator T) (hb : 0 ≤ b) (hz : b < ‖z‖) :
    ∃ r : ℝ, 0 < r ∧ b < ‖z‖ - r ∧ ∀ w ∈ Metric.sphere z r, w ∈ resolventSet ℂ T := by
  obtain ⟨d,hd,hl⟩ := exists_between (sub_pos.mpr hz)
  let r := fun n : ℕ => d / ((n:ℝ)+1)
  have hp (n) : 0 < r n := by unfold r; positivity
  have hr (n) : r n ≤ d := div_le_self hd.le (by simp)
  by_contra! hn
  choose w hw hs using fun n => hn (r n) (hp n) (by linarith [hr n])
  have h (n) : dist (w n) z = r n := hw n
  refine compact_levels hc (δ := ‖z‖ - d) (by linarith) w ?_ ?_ hs
  · intro i j hij
    have he : r i = r j := by rw [← h,hij,h]
    unfold r at he
    field_simp at he
    have he : (i:ℝ) = j := by linarith
    exact_mod_cast he
  · intro n
    have he := norm_sub_norm_le z (w n)
    rw [← dist_eq_norm,dist_comm,h] at he
    linarith [hr n]

theorem max_resolvent {r : ℝ} (hr : 0 < r)
    (hs : ∀ w ∈ spectrum ℂ T, ‖w‖ < ‖z‖ - r) :
    z ∈ resolventSet ℂ T ∧
    ∃ w ∈ Metric.sphere z r, ‖resolvent T z‖ ≤ ‖resolvent T w‖ := by
  have h (w) (hw : w ∈ closure (Metric.ball z r)) : w ∈ resolventSet ℂ T := by
    by_contra hn
    have he := norm_sub_norm_le z w
    rw [← dist_eq_norm,dist_comm] at he
    have h' := Metric.mem_closedBall.mp (Metric.closure_ball_subset_closedBall hw)
    linarith [hs w hn]
  have hd : DifferentiableOn ℂ (resolvent T) (closure (Metric.ball z r)) :=
    fun w hw => (spectrum.hasDerivAt_resolvent_const_left (h w hw)).differentiableAt.differentiableWithinAt
  have hz := Metric.mem_ball_self (x := z) hr
  obtain ⟨w,hw,hm⟩ := Complex.exists_mem_frontier_isMaxOn_norm Metric.isBounded_ball
    ⟨z,hz⟩ hd.diffContOnCl
  rw [frontier_ball _ hr.ne'] at hw
  exact ⟨h z (subset_closure hz),w,hw,hm (subset_closure hz)⟩

end Toda.Transfer
