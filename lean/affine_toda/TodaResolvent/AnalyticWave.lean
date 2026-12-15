module

public import TodaResolvent.AnalyticLift

/-! Analytic families of decaying exponentials times bounded profiles,
in L² of the left or right half-line. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Complex MeasureTheory Filter Topology Toda.Domain
variable {z : ℂ} {k : ℂ → ℂ} {f : ℝ → ℂ} {C : ℝ}

theorem weighted {μ : Measure ℝ} (m : μ ≤ volume) (a : AnalyticAt ℂ k z)
    (cf : Continuous f) (b : ∀ᵐ x ∂μ, ‖f x‖ ≤ C)
    (h : ∀ᶠ u in 𝓝 (k z), ∃ r : ℝ, 0 < r ∧ ∀ᵐ x ∂μ, u.re*x ≤ -(3*r*|x|)) :
    ∃ F : ℂ → Lp ℂ 2 μ, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂μ, F w x = exp (k w*x) * f x := by
  have ha : AnalyticAt ℂ (family μ f) (k z) := by
    apply analyticAt_iff_eventually_differentiableAt.mpr
    filter_upwards [h] with u hu
    obtain ⟨r,p,hr⟩ := hu
    exact differentiable m cf b p hr
  refine ⟨family μ f ∘ k, ha.comp a, ?_⟩
  filter_upwards [a.continuousAt.eventually h] with w hw
  obtain ⟨r,p,hr⟩ := hw
  exact value m cf b (show 0 < 3*r by positivity) hr

theorem left (a : AnalyticAt ℂ k z) (p : 0 < (k z).re)
    (cf : Continuous f) (b : ∀ x : ℝ, x ≤ 0 → ‖f x‖ ≤ C) :
    ∃ F : ℂ → Lp ℂ 2 leftMeasure, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂leftMeasure, F w x = exp (k w*x) * f x := by
  have e : ∀ᵐ x ∂leftMeasure, x ≤ 0 := ae_restrict_mem measurableSet_Iic
  refine weighted Measure.restrict_le_self a cf (e.mono b) ?_
  filter_upwards [(continuous_re.tendsto (k z)).eventually (lt_mem_nhds p)] with u hu
  change 0 < u.re at hu
  refine ⟨u.re/3, by positivity, ?_⟩
  filter_upwards [e] with x hx
  rw [abs_of_nonpos hx]
  exact le_of_eq (by ring)

theorem right (a : AnalyticAt ℂ k z) (p : (k z).re < 0)
    (cf : Continuous f) (b : ∀ x : ℝ, 0 ≤ x → ‖f x‖ ≤ C) :
    ∃ F : ℂ → Lp ℂ 2 rightMeasure, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂rightMeasure, F w x = exp (k w*x) * f x := by
  have e : ∀ᵐ x ∂rightMeasure, 0 < x := ae_restrict_mem measurableSet_Ioi
  refine weighted Measure.restrict_le_self a cf (e.mono fun x hx => b x hx.le) ?_
  filter_upwards [(continuous_re.tendsto (k z)).eventually (gt_mem_nhds p)] with u hu
  change u.re < 0 at hu
  refine ⟨-u.re/3, by linarith, ?_⟩
  filter_upwards [e] with x hx
  rw [abs_of_pos hx]
  exact le_of_eq (by ring)

end Toda.HalfPlane
