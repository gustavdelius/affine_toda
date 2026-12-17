module

public import TodaHeat.LaplaceFourier
public import TodaHeat.LaplaceBridge
public import TodaHeat.GaussFourier
public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral

/-! Operator-valued Laplace integrals. At positive times norm
continuity suffices. No uniform continuity at time zero is required. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set Complex
open scoped FourierTransform
open Toda.Laplace (ν)
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {U V : ℝ → E →L[ℂ] E} {C ω c : ℝ}

def line (c y : ℝ) : ℂ := (c:ℂ) + 2*Real.pi*I*y

def verticalInverse (U : ℝ → E →L[ℂ] E) (c y : ℝ) :=
  ∫ t in Ioi (0:ℝ), exp (-line c y*t) • U t

theorem line_re (c y : ℝ) : (line c y).re = c := by simp [line]

theorem real_inverse (U : ℝ → E →L[ℂ] E) (c : ℝ) :
    (∫ t, damped U c t ∂ν) = verticalInverse U c 0 := by
  simp [damped,verticalInverse,line,ofReal_exp]

variable (cont : ContinuousOn U (Ioi 0))
    (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hc : ω < c)
include cont g hc

theorem vertical_integrable (y : ℝ) :
    IntegrableOn (fun t : ℝ => exp (-line c y*t) • U t) (Ioi 0) := by
  have p : ω-c < 0 := sub_neg.mpr hc
  have a : Continuous (fun t : ℝ => exp (-line c y*t)) := by fun_prop
  refine ((integrableOn_exp_mul_Ioi p 0).const_mul C).mono'
    ((a.continuousOn.smul cont).aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  rw [norm_smul,norm_exp,mul_re,ofReal_re,ofReal_im,mul_zero,sub_zero,neg_re,line_re]
  refine (mul_le_mul_of_nonneg_left (g t ht) (Real.exp_pos _).le).trans (le_of_eq ?_)
  rw [mul_left_comm,← Real.exp_add]
  congr 2
  ring

theorem damped_int : Integrable (damped U c) ν := by
  unfold damped
  simpa [IntegrableOn,damped,line,ofReal_exp,ν] using vertical_integrable cont g hc 0

theorem square_int : Integrable (dampedSquare U c) := by
  have a : IntegrableOn (fun t : ℝ => t^2 * Real.exp (-(c-ω)*t)) (Ioi 0) := by
    simpa only [Real.rpow_two,Real.rpow_one] using
      integrableOn_rpow_mul_exp_neg_mul_rpow (by norm_num : (-1:ℝ) < 2) zero_lt_one (sub_pos.mpr hc)
  have b : Continuous (fun t : ℝ => ((Real.exp (-c*t)*t^2 : ℝ) : ℂ)) := by fun_prop
  suffices i : IntegrableOn (fun t : ℝ => ((Real.exp (-c*t)*t^2 : ℝ) : ℂ) • U t) (Ioi 0) from
    i.integrable_indicator measurableSet_Ioi
  refine (a.const_mul C).mono' ((b.continuousOn.smul cont).aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  rw [norm_smul,norm_real,Real.norm_eq_abs,abs_of_nonneg (by positivity)]
  refine (mul_le_mul_of_nonneg_left (g t ht) (by positivity)).trans (le_of_eq ?_)
  rw [show -(c-ω)*t = -c*t + ω*t by ring,Real.exp_add]
  ring

omit cont g hc in
theorem square_sub (U V : ℝ → E →L[ℂ] E) (c : ℝ) :
    dampedSquare (U-V) c = dampedSquare U c - dampedSquare V c := by
  ext1 t
  by_cases ht : 0 < t <;> simp [dampedSquare,ht,smul_sub]

omit cont g hc in
theorem frequency [CompleteSpace E]
    (a : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u)
    (b : ∀ t u : ℝ, 0 < t → 0 < u → V (t+u) = V t * V u)
    (i : Integrable (damped U c) ν) (j : Integrable (damped V c) ν)
    (p : Integrable (dampedSquare U c)) (q : Integrable (dampedSquare V c)) (y : ℝ) :
    𝓕 (dampedSquare (U-V) c) y =
      (2:ℂ) • (verticalInverse U c y ^ 3 - verticalInverse V c y ^ 3) := by
  have e : 𝓕 ((dampedSquare U c - dampedSquare V c) + dampedSquare V c) =
      𝓕 (dampedSquare U c - dampedSquare V c) + 𝓕 (dampedSquare V c) :=
    VectorFourier.fourierIntegral_add Real.continuous_fourierChar (innerSL ℝ).continuous₂
      (p.sub q) q
  rw [sub_add_cancel] at e
  rw [square_sub,eq_sub_iff_add_eq.mpr e.symm,Pi.sub_apply,smul_sub]
  exact congrArg₂ (· - ·) (Gauss.cubic a i y) (Gauss.cubic b j y)

end Toda.Heat
