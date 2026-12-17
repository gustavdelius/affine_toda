module

public import TodaSector.Trace
public import TodaResolvent.TraceIntegral

/-! The trace norm of the difference can blow up at the centre. A local
bound at each point of a fixed circle suffices to integrate the trace. -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Metric Complex MeasureTheory Set
open scoped Real

theorem compact_bound {s : Set ℂ} (hs : IsCompact s) {f : ℂ → ℝ}
    (h : ∀ x ∈ s, ∃ C : ℝ, ∀ᶠ y in 𝓝 x, f y ≤ C) :
    ∃ C : ℝ, ∀ x ∈ s, f x ≤ C := by
  refine hs.induction_on (p := fun t => ∃ C : ℝ, ∀ x ∈ t, f x ≤ C)
    ⟨0,fun _ hx => (notMem_empty _ hx).elim⟩ ?_ ?_ ?_
  · rintro a b sub ⟨C,hC⟩
    exact ⟨C,fun x hx => hC x (sub hx)⟩
  · rintro a b ⟨C,hC⟩ ⟨D,hD⟩
    refine ⟨max C D,fun x hx => ?_⟩
    rcases hx with hx|hx
    · exact (hC x hx).trans (le_max_left _ _)
    · exact (hD x hx).trans (le_max_right _ _)
  · intro x hx
    obtain ⟨C,hC⟩ := h x hx
    exact ⟨{y | f y ≤ C},mem_nhdsWithin_of_mem_nhds hC,C,fun _ hy => hy⟩

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  [CompleteSpace E] [SecondCountableTopology E] {z : ℂ} {r : ℝ}

theorem circle_trace {F : ℂ → E →L[ℂ] E} {g : ℂ → ℂ}
    (hr : 0 ≤ r) (i : CircleIntegrable F z r)
    (h : ∀ w ∈ sphere z r, Schatten.HasTrace (F w) (g w))
    (b : ∀ w ∈ sphere z r, ∃ C : ℝ, ∀ᶠ y in 𝓝 w, (F y).nuclearENorm.toReal ≤ C) :
    Schatten.HasTrace (∮ w in C(z,r), F w) (∮ w in C(z,r), g w) := by
  obtain ⟨K,hK⟩ := compact_bound (isCompact_sphere z r) b
  unfold circleIntegral
  rw [intervalIntegral.integral_of_le Real.two_pi_pos.le,
    intervalIntegral.integral_of_le Real.two_pi_pos.le]
  refine Sector.trace_integral (m := fun _ => |r| * K) i.out.1
    (Eventually.of_forall fun θ => Sector.trace_smul _ (h _ (circleMap_mem_sphere z hr θ)))
    (Eventually.of_forall fun θ => ?_) (integrable_const _)
  rw [ContinuousLinearMap.nuclearENorm_smul,ENNReal.toReal_mul,toReal_eNorm,
    deriv_circleMap,norm_mul,norm_I,mul_one,norm_circleMap_zero]
  exact mul_le_mul_of_nonneg_left (hK _ (circleMap_mem_sphere z hr θ)) (abs_nonneg _)

variable {R R₀ : ℂ → E →L[ℂ] E} {d : ℂ → ℂ}

/-- The logarithmic derivative gives the ordinary Hilbert trace of the
Riesz projection. The sign is for resolvents of the form (A − w)⁻¹. -/
theorem residue (free : AnalyticAt ℂ R₀ z) (mer : MeromorphicAt R z)
    (tr : ∀ᶠ w in 𝓝[≠] z, Schatten.HasTrace (R₀ w - R w) (logDeriv d w))
    (bd : ∀ᶠ w in 𝓝[≠] z, ∃ C : ℝ, ∀ᶠ y in 𝓝 w, (R₀ y - R y).nuclearENorm.toReal ≤ C)
    (hd : MeromorphicAt d z) {n : ℤ} (ho : meromorphicOrderAt d z = n) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), Schatten.HasTrace (Riesz.projection R z r) (n : ℂ) := by
  filter_upwards [Contour.order hd ho, Contour.spheres (tr.and (bd.and mer.eventually_analyticAt)),
    self_mem_nhdsWithin,
    (eventually_closedBall_subset free.eventually_analyticAt).filter_mono nhdsWithin_le_nhds]
      with r ord h hr h₀
  have pos : 0 < r := hr
  have cr : ContinuousOn R (sphere z r) :=
    fun w hw => (h w hw).2.2.continuousAt.continuousWithinAt
  have g : DifferentiableOn ℂ R₀ (closedBall z r) :=
    fun _ hw => (h₀ hw).differentiableAt.differentiableWithinAt
  have e := DiffContOnCl.circleIntegral_eq_zero pos.le
    (g.mono closure_ball_subset_closedBall).diffContOnCl
  have i := (g.continuousOn.mono sphere_subset_closedBall).circleIntegrable pos.le
  have j := cr.circleIntegrable pos.le
  have p := Sector.trace_smul (2*π*I:ℂ)⁻¹ (circle_trace
    (F := fun w => R₀ w - R w) (g := logDeriv d) pos.le (i.sub j)
    (fun w hw => (h w hw).1) (fun w hw => (h w hw).2.1))
  rw [circleIntegral.integral_sub i j,e,zero_sub,smul_neg,ord,smul_eq_mul,
      inv_mul_cancel_left₀ (mul_ne_zero (mul_ne_zero two_ne_zero
        (ofReal_ne_zero.mpr Real.pi_ne_zero)) I_ne_zero)] at p
  rw [Riesz.projection,neg_smul]
  exact p

end Toda.Mult
