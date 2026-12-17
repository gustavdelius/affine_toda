module

public import TodaHeat.GaussMoment

/-! The Laplace transform of a signed heat contribution, including
the cases of a threshold root and a zero energy. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter Topology MeasureTheory Set Real

theorem weighted {b : ℝ} (hb : 0 < b) (a : ℝ) :
    IntegrableOn (fun t => exp (-b*t) * erf (a * Real.sqrt t)) (Ioi 0) ∧
    (∫ t in Ioi (0:ℝ), exp (-b*t) * erf (a * Real.sqrt t)) =
      a / (Real.sqrt (b+a^2) * b) := by
  constructor
  · have c : Continuous (fun t : ℝ => erf (a * Real.sqrt t)) := erf_cont.comp (by fun_prop)
    exact Integrable.mul_bdd (integrableOn_exp_mul_Ioi (neg_neg_of_pos hb) 0)
      c.aestronglyMeasurable (Eventually.of_forall fun _ => erf_bound _)
  rw [← integral_comp_rpow_Ioi_of_pos zero_lt_two,← moment_integral hb a]
  refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
  rw [show (2:ℝ)-1 = 1 by norm_num, Real.rpow_one,Real.rpow_two,
    Real.sqrt_sq (le_of_lt hx),smul_eq_mul,moment,mul_assoc (2*x)]

theorem laplace {M a s : ℝ} (hs : 0 < s) (ha : a^2 ≤ M^2) :
    IntegrableOn (fun t => exp (-s*t) * term M a t) (Ioi 0) ∧
    (∫ t in Ioi (0:ℝ), exp (-s*t) * term M a t) =
      a / (Real.sqrt (M^2+s) * (M^2+s-a^2)) := by
  have h : 0 < M^2+s-a^2 := by linarith
  have e (t : ℝ) : exp (-s*t) * term M a t = exp (-(M^2+s-a^2)*t) * erf (a * Real.sqrt t) := by
    rw [term,← mul_assoc,← exp_add]
    ring_nf
  simp_rw [e]
  simpa only [sub_add_cancel] using weighted h a

end Toda.Gauss
