module

public import TodaHeat.GaussBase

/-! Integration by parts after the square root substitution.
The combined exponential in the differentiated term is a Gaussian. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter Topology MeasureTheory Set Real

def moment (b a x : ℝ) := 2 * x * exp (-b*x^2) * erf (a*x)

theorem diff (b a x : ℝ) :
    HasDerivAt (fun y => exp (-b*y^2) * erf (a*y))
      ((2*a / Real.sqrt Real.pi) * exp (-(b+a^2)*x^2) - b * moment b a x) x := by
  have d := ((hasDerivAt_id' x).pow 2).const_mul (-b)
  have e := (erf_deriv (a*x)).comp x ((hasDerivAt_id' x).const_mul a)
  refine (d.exp.mul e).congr_deriv ?_
  rw [show -(b+a^2)*x^2 = -b*x^2 + -(a*x)^2 by ring,exp_add]
  unfold moment
  norm_num
  ring

theorem moment_integral {b : ℝ} (hb : 0 < b) (a : ℝ) :
    (∫ x in Ioi (0:ℝ), moment b a x) =
      a / (Real.sqrt (b+a^2) * b) := by
  have c : Continuous (fun x : ℝ => erf (a*x)) := erf_cont.comp (by fun_prop)
  have i : Integrable (fun x : ℝ => exp (-b*x^2) * erf (a*x)) :=
    (integrable_exp_neg_mul_sq hb).mul_bdd c.aestronglyMeasurable
      (Eventually.of_forall fun x => erf_bound (a*x))
  have m : Integrable (moment b a) := by
    have t := ((integrable_mul_exp_neg_mul_sq hb).const_mul 2).mul_bdd c.aestronglyMeasurable
      (Eventually.of_forall fun x => erf_bound (a*x))
    unfold moment
    simpa only [← mul_assoc] using t
  have p : 0 < b + a^2 := by positivity
  have j : Integrable (fun x : ℝ => (2*a / Real.sqrt Real.pi) * exp (-(b+a^2)*x^2)) :=
    (integrable_exp_neg_mul_sq p).const_mul _
  have k : Integrable (fun x : ℝ => b * moment b a x) := m.const_mul _
  have g : IntegrableOn (fun x : ℝ =>
      (2*a / Real.sqrt Real.pi) * exp (-(b+a^2)*x^2) - b * moment b a x) (Ioi 0) :=
    (j.sub k).integrableOn
  have t := tendsto_zero_of_hasDerivAt_of_integrableOn_Ioi (fun x _ => diff b a x) g i.integrableOn
  have q := integral_Ioi_of_hasDerivAt_of_tendsto' (fun x _ => diff b a x) g t
  rw [integral_sub j.integrableOn k.integrableOn,integral_const_mul,integral_const_mul,
    integral_gaussian_Ioi,Real.sqrt_div Real.pi_pos.le,mul_zero,erf_zero,mul_zero,sub_zero] at q
  have y : 0 < Real.sqrt Real.pi := by positivity
  have w : 0 < Real.sqrt (b+a^2) := by positivity
  apply (mul_left_cancel₀ hb.ne')
  rw [← sub_eq_zero.mp q]
  field_simp

end Toda.Gauss
