module

public import TodaWell.WavesBase
public import Mathlib.MeasureTheory.Function.L2Space

/-! The nonzero square-integrable bound mode and its normalization. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Real MeasureTheory Set

def bound (a x : ℝ) := (cosh (a*x))⁻¹

theorem bound_deriv (a x : ℝ) :
    HasDerivAt (bound a) (-slope a x * bound a x) x := by
  have p := (hasDerivAt_cosh (a*x)).comp x ((hasDerivAt_id' x).const_mul a)
  refine (p.inv (cosh_pos (a*x)).ne').congr_deriv ?_
  simp only [Function.comp_def,bound,slope,tanh_eq_sinh_div_cosh,div_eq_mul_inv]
  ring

theorem bound_equation (M a x : ℝ) :
    -deriv (deriv (bound a)) x + (M^2+potential a x)*bound a x = (M^2-a^2)*bound a x := by
  have e : deriv (bound a) = -slope a * bound a :=
    funext fun _ => (bound_deriv _ _).deriv
  rw [e,((slope_deriv a x).neg.mul (bound_deriv a x)).deriv,Pi.neg_apply,potential_bump,bump]
  ring

variable {a : ℝ} (ha : 0 < a)
include ha

theorem bump_integrable : Integrable (bump a) := by
  have r : IntegrableOn (bump a) (Ioi 0) :=
    integrableOn_Ioi_deriv_of_nonneg' (fun x _ => slope_deriv a x)
      (fun x _ => by rw [bump_eq]; positivity) (slope_right ha)
  rw [← integrableOn_univ,← Iic_union_Ioi (a := (0:ℝ)),integrableOn_union]
  refine ⟨?_,r⟩
  rw [← Measure.map_neg_eq_self (volume : Measure ℝ)]
  let u : MeasurableEmbedding fun x : ℝ => -x := (Homeomorph.neg ℝ).measurableEmbedding
  rw [u.integrableOn_map_iff]
  have e (x : ℝ) : bump a (-x) = bump a x := by
    rw [bump_eq,bump_eq,mul_neg,cosh_neg]
  simp only [Function.comp_def,e,neg_preimage,neg_Iic,neg_zero]
  exact Iff.mpr integrableOn_Ici_iff_integrableOn_Ioi r

theorem bump_mass : (∫ x, bump a x) = 2*a := by
  rw [integral_of_hasDerivAt_of_tendsto (slope_deriv a) (bump_integrable ha)
    (slope_left ha) (slope_right ha)]
  ring

theorem bound_mode :
    MemLp (bound a) 2 volume ∧ (∫ x, (bound a x)^2) = 2/a ∧ bound a 0 = 1 := by
  have h : (fun x => (bound a x)^2) = fun x => bump a x / a^2 := by
    funext x
    rw [bound,bump_eq]
    field_simp [(cosh_pos (a*x)).ne']
  have c : Continuous (bound a) := continuous_iff_continuousAt.mpr
    (fun x => (bound_deriv a x).continuousAt)
  refine ⟨(memLp_two_iff_integrable_sq c.aestronglyMeasurable).mpr ?_,?_,by simp [bound]⟩
  · rw [h]
    exact (bump_integrable ha).div_const _
  · rw [h,integral_div,bump_mass ha]
    field_simp

end Toda.Well
