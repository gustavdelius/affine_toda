module

public import Mathlib.Analysis.Complex.CauchyIntegral
public import Mathlib.Analysis.Meromorphic.Order
public import Mathlib.Analysis.Calculus.LogDeriv

/-! The local argument principle, including poles, with no global divisor assumptions. -/
@[expose] public section
noncomputable section
namespace Toda.Contour
open Complex Filter Topology Metric Set
open scoped Real

variable {z : ℂ} {d : ℂ → ℂ} {n : ℤ}

theorem spheres {P : ℂ → Prop} (h : ∀ᶠ w in 𝓝[≠] z, P w) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), ∀ w ∈ sphere z r, P w := by
  obtain ⟨s,hs,t⟩ := Metric.mem_nhdsWithin_iff.mp h
  filter_upwards [self_mem_nhdsWithin, (gt_mem_nhds hs).filter_mono nhdsWithin_le_nhds] with r hr lt
  intro w hw
  have e := mem_sphere.mp hw
  exact t ⟨mem_ball.mpr (e.trans_lt lt), dist_pos.mp (e.symm ▸ (show 0 < r from hr))⟩

theorem local_form (hd : MeromorphicAt d z) (ho : meromorphicOrderAt d z = n) :
    ∃ g : ℂ → ℂ, AnalyticAt ℂ g z ∧ g z = n ∧
      ∀ᶠ w in 𝓝[≠] z, logDeriv d w = (w-z)⁻¹ • g w := by
  obtain ⟨u,hu,ne,e⟩ := (meromorphicOrderAt_eq_int_iff hd).mp ho
  have h : AnalyticAt ℂ (logDeriv u) z := hu.deriv.div hu ne
  refine ⟨fun w => n + (w-z)*logDeriv u w,
    analyticAt_const.add ((analyticAt_id.sub analyticAt_const).mul h), by simp, ?_⟩
  have he : d =ᶠ[𝓝[≠] z] fun w => (w-z)^n * u w := e
  filter_upwards [logDeriv_congr_nhdsNE he, self_mem_nhdsWithin,
    hu.eventually_analyticAt.filter_mono nhdsWithin_le_nhds,
    (hu.continuousAt.eventually_ne ne).filter_mono nhdsWithin_le_nhds] with w hw wn aw nu
  have nz := sub_ne_zero.mpr (show w ≠ z from wn)
  have diff : DifferentiableAt ℂ (fun w => w-z) w := by fun_prop
  have df : DifferentiableAt ℂ (fun w => (w-z)^n) w := diff.zpow (Or.inl nz)
  rw [hw, logDeriv_fun_mul (f := fun u => (u-z)^n) (g := u) w (zpow_ne_zero n nz) nu df aw.differentiableAt,
    logDeriv_fun_zpow diff, logDeriv_apply, (hasDerivAt_id' w |>.sub_const z).deriv, smul_eq_mul]
  field_simp

theorem order (hd : MeromorphicAt d z) (ho : meromorphicOrderAt d z = n) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), (∮ w in C(z,r), logDeriv d w) = (2*π*I:ℂ) * n := by
  obtain ⟨g,hg,hz,e⟩ := local_form hd ho
  obtain ⟨s,hs,sub⟩ := Metric.mem_nhds_iff.mp hg.eventually_analyticAt
  filter_upwards [spheres e, self_mem_nhdsWithin,
    (gt_mem_nhds hs).filter_mono nhdsWithin_le_nhds] with r h hr lt
  have pos : 0 < r := hr
  have diff : DifferentiableOn ℂ g (closedBall z r) :=
    fun w hw => (sub (closedBall_subset_ball lt hw)).differentiableAt.differentiableWithinAt
  rw [circleIntegral.integral_congr pos.le (show EqOn (fun w => logDeriv d w)
    (fun w => (w-z)⁻¹ • g w) (sphere z r) from fun w hw => h w hw),
    diff.circleIntegral_sub_inv_smul (mem_ball_self pos), hz, smul_eq_mul]

end Toda.Contour
