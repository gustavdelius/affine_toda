module

public import TodaContinuum.GreenVolterra
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import TodaFluctuation.JostFrame

/-! Differentiating moments with a moving cut for a continuous compactly
supported perturbation. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open MeasureTheory Filter Topology Set Complex
variable {A : ℝ} {f : ℝ → ℂ}

abbrev box (A : ℝ) := volume.restrict (Icc (-A) A)
def front (A : ℝ) (f : ℝ → ℂ) (t : ℝ) := ∫ y, if y < t then f y else 0 ∂box A
def back (A : ℝ) (f : ℝ → ℂ) (t : ℝ) := ∫ y, if y < t then 0 else f y ∂box A

theorem box_support (A : ℝ) : ∀ᵐ y ∂box A, y ∈ Icc (-A) A :=
  ae_restrict_mem measurableSet_Icc

theorem front_eq (h : ∀ t, t ∉ Icc (-A) A → f t = 0) (t : ℝ) :
    front A f t = ∫ y in Iio t, f y := by
  have e : (Icc (-A) A).indicator ((Iio t).indicator f) = (Iio t).indicator f := by
    funext y
    by_cases u : y ∈ Icc (-A) A
    · exact indicator_of_mem u _
    rw [indicator_of_notMem u,indicator]
    split <;> simp [h y u]
  rw [← integral_indicator measurableSet_Iio,← e,integral_indicator measurableSet_Icc]
  rfl

theorem front_deriv (cf : Continuous f) (h : ∀ t, t ∉ Icc (-A) A → f t = 0) (t : ℝ) :
    HasDerivAt (front A f) (f t) t := by
  have i : Integrable f := cf.integrable_of_hasCompactSupport
    (HasCompactSupport.of_support_subset_isCompact isCompact_Icc
      (fun y hy => Classical.byContradiction fun u => hy (h y u)))
  have d := intervalIntegral.integral_hasDerivAt_right (cf.intervalIntegrable 0 t)
    cf.aestronglyMeasurable.stronglyMeasurableAtFilter cf.continuousAt
  have e : front A f = fun y => (∫ u in 0..y, f u) + ∫ u in Iio (0 : ℝ), f u := by
    funext y
    rw [front_eq h,← intervalIntegral.integral_Iio_sub_Iio' i.integrableOn i.integrableOn,
       sub_add_cancel]
  rw [e]
  exact d.add_const _

theorem back_deriv (cf : Continuous f) (h : ∀ t, t ∉ Icc (-A) A → f t = 0) (t : ℝ) :
    HasDerivAt (back A f) (-f t) t := by
  have i : Integrable f (box A) := cf.integrableOn_Icc
  have e : back A f = fun y => (∫ u, f u ∂box A) - front A f y := by
    funext y
    have k : Integrable (fun u => if u < y then f u else 0) (box A) :=
      i.indicator measurableSet_Iio
    rw [front,back,← integral_sub i k]
    apply integral_congr_ae
    filter_upwards with u
    split <;> simp
  rw [e]
  exact (front_deriv cf h t).const_sub _

theorem front_free {t : ℝ} (h : t < -A) (f : ℝ → ℂ) : front A f t = 0 := by
  rw [front]
  apply integral_eq_zero_of_ae
  filter_upwards [box_support A] with y hy
  simp [not_lt.mpr (h.le.trans hy.1)]

theorem back_free {t : ℝ} (h : A < t) (f : ℝ → ℂ) : back A f t = 0 := by
  rw [back]
  apply integral_eq_zero_of_ae
  filter_upwards [box_support A] with y hy
  simp [hy.2.trans_lt h]

end Toda.Green
