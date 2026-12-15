module

public import TodaResolvent.Trace
public import TodaResolvent.Contour
public import TodaResolvent.RieszContour

/-! Move the trace through a contour integral in the trace norm. -/
@[expose] public section
noncomputable section
namespace Toda.Trace
open Filter Topology Metric Complex
open scoped Real
variable {E T : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup T] [NormedSpace ℂ T] [CompleteSpace T] [CompleteSpace E]

theorem circle_map {F : Type*} [NormedAddCommGroup F] [NormedSpace ℂ F] [CompleteSpace F]
    {z : ℂ} {r : ℝ} {f : ℂ → T}
    (L : T →L[ℂ] F) (h : CircleIntegrable f z r) :
    L (∮ w in C(z,r), f w) = ∮ w in C(z,r), L (f w) := by
  rw [circleIntegral, ← L.intervalIntegral_comp_comm h.out]
  simp only [circleIntegral, map_smul]

variable {z : ℂ} {R R₀ : ℂ → E →L[ℂ] E} {D : ℂ → T} {d : ℂ → ℂ}

theorem residue (M : Model T E) (free : AnalyticAt ℂ R₀ z)
    (mer : MeromorphicAt R z) (cont : ∀ᶠ w in 𝓝[≠] z, ContinuousAt D w)
    (delta : ∀ᶠ w in 𝓝[≠] z, M.op (D w) = R₀ w - R w)
    (trace : ∀ᶠ w in 𝓝[≠] z, M.tr (D w) = logDeriv d w)
    (hd : MeromorphicAt d z) {n : ℤ} (ho : meromorphicOrderAt d z = n) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), ∃ a : T, M.op a = Riesz.projection R z r ∧ M.tr a = n := by
  filter_upwards [Contour.order hd ho, Contour.spheres (cont.and (delta.and
    (trace.and mer.eventually_analyticAt))), self_mem_nhdsWithin,
    (eventually_closedBall_subset free.eventually_analyticAt).filter_mono nhdsWithin_le_nhds]
      with r ord h hr h₀
  have pos : 0 < r := hr
  have cd : ContinuousOn D (sphere z r) := fun w hw => (h w hw).1.continuousWithinAt
  have cr : ContinuousOn R (sphere z r) :=
    fun w hw => (h w hw).2.2.2.continuousAt.continuousWithinAt
  have g : DifferentiableOn ℂ R₀ (closedBall z r) := fun _ hw => (h₀ hw).differentiableAt.differentiableWithinAt
  have e := DiffContOnCl.circleIntegral_eq_zero pos.le
    (g.mono closure_ball_subset_closedBall).diffContOnCl
  have di := cd.circleIntegrable pos.le
  refine ⟨(2*π*I:ℂ)⁻¹ • ∮ w in C(z,r), D w, ?_, ?_⟩
  · have q : Set.EqOn (fun w => M.op (D w)) (fun w => R₀ w - R w) (sphere z r) :=
      fun w hw => (h w hw).2.1
    rw [map_smul, circle_map _ di, circleIntegral.integral_congr pos.le q,
      circleIntegral.integral_sub ((g.continuousOn.mono sphere_subset_closedBall).circleIntegrable pos.le)
        (cr.circleIntegrable pos.le), e, zero_sub, smul_neg, Riesz.projection, neg_smul]
  · have q : Set.EqOn (fun w => M.tr (D w)) (logDeriv d) (sphere z r) :=
      fun w hw => (h w hw).2.2.1
    rw [map_smul, circle_map _ di, circleIntegral.integral_congr pos.le q, ord,
      smul_eq_mul, inv_mul_cancel_left₀]
    exact mul_ne_zero (mul_ne_zero two_ne_zero (ofReal_ne_zero.mpr Real.pi_ne_zero)) I_ne_zero

end Toda.Trace
