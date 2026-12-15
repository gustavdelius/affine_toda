module

public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! The real error function and signed heat contribution of a channel. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter Topology MeasureTheory Set Real

def erf (x : ℝ) := 2 / Real.sqrt Real.pi * ∫ y in (0:ℝ)..x, Real.exp (-(y^2))

def term (M a t : ℝ) := Real.exp (-t*(M^2-a^2)) * erf (a * Real.sqrt t)

theorem erf_zero : erf 0 = 0 := by simp [erf]

theorem erf_neg (x : ℝ) : erf (-x) = -erf x := by
  have h := intervalIntegral.integral_comp_neg (fun y : ℝ => exp (-(y^2))) (a := 0) (b := x)
  simp only [neg_sq,neg_zero] at h
  rw [erf,erf,h,intervalIntegral.integral_symm (-x) 0,mul_neg]

theorem erfc (x : ℝ) :
    (∫ y in Ioi x, exp (-(y^2))) = Real.sqrt Real.pi / 2 * (1 - erf x) := by
  have i : Integrable (fun y : ℝ => exp (-(y^2))) := by
    simpa using integrable_exp_neg_mul_sq (b := 1) zero_lt_one
  have h : (∫ y in Ioi (0:ℝ), exp (-(y^2))) = Real.sqrt Real.pi / 2 := by
    simpa using integral_gaussian_Ioi 1
  have t := intervalIntegral.integral_Ioi_sub_Ioi' (a := 0) (b := x)
    i.integrableOn i.integrableOn
  rw [erf,← t,h]
  have p : 0 < Real.sqrt Real.pi := by positivity
  field_simp
  ring

theorem erf_bound (x : ℝ) : ‖erf x‖ ≤ 1 := by
  have u (z : ℝ) : erf z ≤ 1 := by
    have h : 0 ≤ ∫ y in Ioi z, exp (-(y^2)) := integral_nonneg fun _ => (exp_pos _).le
    rw [erfc] at h
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_right h (by positivity))
  rw [Real.norm_eq_abs,abs_le]
  exact ⟨neg_le.mp (by rw [← erf_neg]; exact u _),u x⟩

theorem erf_deriv (x : ℝ) : HasDerivAt erf (2 / Real.sqrt Real.pi * exp (-(x^2))) x := by
  have c : Continuous (fun y : ℝ => exp (-(y^2))) := by fun_prop
  exact (intervalIntegral.integral_hasDerivAt_right (c.intervalIntegrable 0 x)
    c.aestronglyMeasurable.stronglyMeasurableAtFilter c.continuousAt).const_mul _

theorem erf_cont : Continuous erf :=
  continuous_iff_continuousAt.mpr fun x => (erf_deriv x).continuousAt

theorem term_cont (M a : ℝ) : Continuous (term M a) := by
  unfold term
  exact Continuous.mul (by fun_prop) (erf_cont.comp (by fun_prop))

theorem term_neg (M a t : ℝ) : term M (-a) t = -term M a t := by
  simp only [term,neg_sq,neg_mul,erf_neg,mul_neg]

theorem term_zero (M t : ℝ) : term M 0 t = 0 := by simp [term,erf_zero]

end Toda.Gauss
