module

public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper
public import Mathlib.MeasureTheory.Integral.Prod

/-! Evaluate the continuum correction by introducing a second variable.
The integrand has a Gaussian marginal in momentum, and the other marginal
gives the desired Cauchy denominator by the substitution u = y². -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set Real Filter
variable {a t y : ℝ}

def joint (a y k : ℝ) := 2*y*exp (-(k^2+a^2)*y^2)

def weight (a t k : ℝ) := exp (-(k^2+a^2)*t) / (k^2+a^2)

def density (M a t k : ℝ) := exp (-t*(M^2+k^2)) * (-2*a)/(π*(k^2+a^2))

theorem gaussian (a y : ℝ) (hy : 0 < y) :
    IntegrableOn (joint a y) (Ioi 0) ∧
    (∫ k in Ioi (0:ℝ), joint a y k) = √π * exp (-(a^2)*y^2) := by
  have e : joint a y = fun k => (2*y*exp (-(a^2)*y^2)) * exp (-(y^2)*k^2) := by
    funext k
    rw [joint,mul_assoc (2*y),← exp_add]
    ring_nf
  rw [e,integral_const_mul,integral_gaussian_Ioi,sqrt_div pi_pos.le,sqrt_sq hy.le]
  refine ⟨((integrable_exp_neg_mul_sq (pow_pos hy 2)).const_mul _).integrableOn,?_⟩
  field_simp

theorem time_integral (ha : 0 < a) (ht : 0 ≤ t) (k : ℝ) :
    (∫ y in Ioi (√t), joint a y k) = weight a t k := by
  have sub := integral_comp_rpow_Ioi_of_pos'
    (g := fun u : ℝ => exp (-(k^2+a^2) * u)) (by norm_num : (0:ℝ) < 2) ht
  have b : 0 < k^2 + a^2 := by positivity
  rw [integral_exp_mul_Ioi (neg_neg_of_pos b)] at sub
  simpa only [joint,weight,sqrt_eq_rpow,one_div,show (2:ℝ)-1 = 1 by norm_num,rpow_one,
    smul_eq_mul,rpow_two,neg_div_neg_eq] using sub

theorem integrable_joint (ha : 0 < a) (c : ℝ) (hc : 0 ≤ c) :
    Integrable (Function.uncurry (joint a))
      ((volume.restrict (Ioi c)).prod (volume.restrict (Ioi 0))) := by
  have h : Continuous (Function.uncurry (joint a)) := by unfold Function.uncurry joint; fun_prop
  refine (integrable_prod_iff h.aestronglyMeasurable).mpr ⟨?_,?_⟩
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with y hy
    exact (gaussian a y (lt_of_le_of_lt hc hy)).1
  have b : Integrable (fun y => √π * exp (-(a^2)*y^2)) (volume.restrict (Ioi c)) :=
    ((integrable_exp_neg_mul_sq (pow_pos ha 2)).const_mul _).restrict
  apply b.congr
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with y hy
  have p := lt_of_le_of_lt hc (mem_Ioi.mp hy)
  rw [← (gaussian a y p).2]
  apply integral_congr_ae
  filter_upwards with k
  exact (Real.norm_of_nonneg (show 0 ≤ joint a y k by unfold joint; positivity)).symm

theorem marginal (ha : 0 < a) (ht : 0 ≤ t) :
    IntegrableOn (weight a t) (Ioi 0) ∧
    (∫ k in Ioi (0:ℝ), weight a t k) =
      √π * (a⁻¹ * ∫ v in Ioi (a*√t), exp (-(v^2))) := by
  have i := integrable_joint ha _ (sqrt_nonneg t)
  refine ⟨i.integral_prod_right.congr (Eventually.of_forall (time_integral ha ht)),?_⟩
  simp_rw [← time_integral ha ht]
  rw [← integral_integral_swap i]
  have e : (∫ y in Ioi (√t), ∫ k in Ioi (0:ℝ), joint a y k) =
      ∫ y in Ioi (√t), √π * exp (-((a*y)^2)) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun y p => ?_
    rw [(gaussian a y (lt_of_le_of_lt (sqrt_nonneg _) p)).2,mul_pow,neg_mul]
  rw [e,integral_const_mul]
  exact congrArg (fun t => √π * t)
    (integral_comp_mul_left_Ioi (fun y => exp (-(y^2))) (√t) ha)

end Toda.Phase
