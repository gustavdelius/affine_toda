module

public import TodaHeat.LaplaceMoment

/-! A nonzero value is detected by a tent function in the exponential coordinate. -/
@[expose] public section
noncomputable section
namespace Toda.Laplace
open Filter Topology MeasureTheory Set

theorem Moments.zero {f : ℝ → ℝ} (h : Moments f) (cf : ContinuousOn f (Ioi 0))
    {x : ℝ} (hx : 0 < x) : f x = 0 := by
  by_contra ne
  have c : ContinuousAt f x := cf.continuousAt (isOpen_Ioi.mem_nhds hx)
  have s : ∀ᶠ t in 𝓝 x, 0 < f x * f t :=
    (continuousAt_const.mul c).eventually (lt_mem_nhds (mul_self_pos.mpr ne))
  have l : Tendsto (-Real.log) (𝓝 (Real.exp (-x))) (𝓝 x) := by
    simpa using (Real.continuousAt_log (Real.exp_pos (-x)).ne').neg.tendsto
  obtain ⟨δ,d,b⟩ := Metric.eventually_nhds_iff.mp (l.eventually s)
  let φ := fun y : ℝ => f x * max 0 (δ - dist y (Real.exp (-x)))
  have cp : Continuous φ := by unfold φ; fun_prop
  have bound (y) : |φ y| ≤ |f x| * δ := by
    unfold φ
    rw [abs_mul,abs_of_nonneg (le_max_left (0:ℝ) (δ - dist y (Real.exp (-x))))]
    exact mul_le_mul_of_nonneg_left (max_le d.le (sub_le_self _ dist_nonneg)) (abs_nonneg _)
  obtain ⟨i,z⟩ := h.test cp bound
  let F := fun t => φ (Real.exp (-t)) * f t
  have a : 0 ≤ᵐ[ν] F := by
    filter_upwards with t
    change 0 ≤ f x * max 0 (δ - dist (Real.exp (-t)) (Real.exp (-x))) * f t
    rw [mul_right_comm]
    by_cases p : dist (Real.exp (-t)) (Real.exp (-x)) < δ
    · have e : 0 < f x * f t := by simpa using b p
      exact mul_nonneg e.le (le_max_left _ _)
    rw [max_eq_left (sub_nonpos.mpr (not_lt.mp p)),mul_zero]
  have ae : F =ᵐ[ν] 0 := (integral_eq_zero_iff_of_nonneg_ae a i).mp z
  have u : ContinuousOn F (Ioi 0) :=
    (cp.comp (Real.continuous_exp.comp continuous_id.neg)).continuousOn.mul cf
  have e : F x = 0 := Measure.eqOn_open_of_ae_eq ae isOpen_Ioi u continuousOn_const hx
  simp [F,φ,max_eq_right d.le,d.ne',ne] at e

end Toda.Laplace
