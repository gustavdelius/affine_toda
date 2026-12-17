import Normalization
import Mathlib.Analysis.Normed.Operator.Compact.FredholmAlternative
import Mathlib.Analysis.Normed.Algebra.GelfandFormula
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace

set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {T : H →L[ℂ] H} {r s b : ℝ}

theorem growth_obstruction (h : spectralRadius ℂ T = ENNReal.ofReal r)
    (hr : 0 ≤ r) (hs : r < s) (hb : 0 < b) (K : ℝ)
    (he : ∀ n : ℕ, s^n * b ≤ K * ‖T^n‖) : False := by
  obtain ⟨t,ht,hu⟩ := exists_between hs
  have hp := hr.trans_lt ht
  have hsp := hr.trans_lt hs
  have hh := spectrum.pow_norm_pow_one_div_tendsto_nhds_spectralRadius T
  rw [h] at hh
  have h1 := hh.eventually (gt_mem_nhds ((ENNReal.ofReal_lt_ofReal_iff hp).mpr ht))
  have h2 := (tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hp.le hsp.le)
    ((div_lt_one hsp).mpr hu)).const_mul |K|
  rw [mul_zero] at h2
  obtain ⟨n,hn,hc,hk⟩ := (eventually_gt_atTop (0:ℕ) |>.and
    (h1.and (h2.eventually (gt_mem_nhds hb)))).exists
  have hw : ‖T^n‖ ^ (1/(n:ℝ)) < t := (ENNReal.ofReal_lt_ofReal_iff hp).mp hc
  have hn' := pow_le_pow_left₀ (Real.rpow_nonneg (norm_nonneg _) _) hw.le n
  rw [one_div,Real.rpow_inv_natCast_pow (norm_nonneg _) hn.ne'] at hn'
  change |K| * (t/s)^n < b at hk
  rw [div_pow,← mul_div_assoc,div_lt_iff₀ (by positivity)] at hk
  have ha := (he n).trans (mul_le_mul (le_abs_self _) hn' (norm_nonneg _) (abs_nonneg _))
  linarith

omit [CompleteSpace H] in
theorem resolvent_left (hs : (s:ℂ) ∈ resolventSet ℂ T) (x : H) :
    (s:ℂ) • (resolvent T (s:ℂ) x) - T (resolvent T (s:ℂ) x) = x := by
  have hh : (algebraMap ℂ (H →L[ℂ] H) (s:ℂ) - T) * resolvent T (s:ℂ) = 1 :=
    Ring.mul_inverse_cancel _ hs
  simp only [Algebra.algebraMap_eq_smul_one] at hh
  exact congrArg (fun A : H →L[ℂ] H => A x) hh

omit [CompleteSpace H] in
theorem resolvent_right (hs : (s:ℂ) ∈ resolventSet ℂ T) (x : H) :
    resolvent T (s:ℂ) ((s:ℂ) • x - T x) = x := by
  have hh : resolvent T (s:ℂ) * (algebraMap ℂ (H →L[ℂ] H) (s:ℂ) - T) = 1 :=
    Ring.inverse_mul_cancel _ hs
  simp only [Algebra.algebraMap_eq_smul_one] at hh
  exact congrArg (fun A : H →L[ℂ] H => A x) hh

end Toda.Transfer
