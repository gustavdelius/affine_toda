module

public import TodaChannel.StieltjesBase

/-! Evaluate the integral by subtracting two complex logarithms before
taking the limit at infinity. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex MeasureTheory Set Filter Topology

variable {b : ℂ}

def poissonPrimitive (b : ℂ) (k : ℝ) :=
  (log (b+k*I) - log (b-k*I)) / (2*b*I)

theorem poisson_deriv (hb : 0 < b.re) (k : ℝ) :
    HasDerivAt (poissonPrimitive b) (((k:ℂ)^2+b^2)⁻¹) k := by
  have hp : b+k*I ∈ slitPlane := Or.inl (by simpa using hb)
  have hm : b-k*I ∈ slitPlane := Or.inl (by simpa using hb)
  have d := (hasDerivAt_id' (k:ℂ)).mul_const I
  have p := (d.const_add b).clog hp
  have m := (d.const_sub b).clog hm
  refine (((p.sub m).div_const (2*b*I)).comp_ofReal).congr_deriv ?_
  have h := slitPlane_ne_zero hp
  have g := slitPlane_ne_zero hm
  have e : b ≠ 0 := slitPlane_ne_zero (Or.inl hb)
  rw [poisson_factor,div_sub_div _ _ h g,
    show 1*I*(b-k*I) - (b+k*I)*(-(1*I)) = 2*b*I by ring,
    div_right_comm,div_self (mul_ne_zero (mul_ne_zero two_ne_zero e) I_ne_zero),one_div]

theorem poisson_limit (hb : 0 < b.re) :
    Tendsto (poissonPrimitive b) atTop (𝓝 ((Real.pi:ℂ) / (2*b))) := by
  have r : Tendsto (fun k : ℝ => b/(k:ℂ)) atTop (𝓝 0) := by
    simpa only [ofReal_zero,ofReal_inv,mul_zero,div_eq_mul_inv] using
      (tendsto_inv_atTop_zero : Tendsto (fun x : ℝ => x⁻¹) atTop (𝓝 0)).ofReal.const_mul b
  have p := (r.add_const I).clog (by simp [mem_slitPlane_iff])
  have m := (r.sub_const I).clog (by simp [mem_slitPlane_iff])
  have l := (p.sub m).div_const (2*b*I)
  rw [zero_add,zero_sub,log_I,log_neg_I,
    show ((Real.pi:ℂ)/2*I - -(↑Real.pi/2)*I) / (2*b*I) = ↑Real.pi / (2*b) by
      rw [show (Real.pi:ℂ)/2*I - -(↑Real.pi/2)*I = ↑Real.pi*I by ring,
        mul_div_mul_right _ _ I_ne_zero]] at l
  refine l.congr' ?_
  filter_upwards [eventually_gt_atTop (0:ℝ)] with k hk
  have u := ofReal_ne_zero.mpr hk.ne'
  have j : (k:ℂ)*(b/k+I) = b+k*I := by rw [mul_add,mul_div_cancel₀ _ u]
  have f : (k:ℂ)*(b/k-I) = b-k*I := by rw [mul_sub,mul_div_cancel₀ _ u]
  have a : b/k+I ≠ 0 := right_ne_zero_of_mul (a := (k:ℂ)) (by
    rw [j]; exact slitPlane_ne_zero (Or.inl (by simpa using hb)))
  have d : b/k-I ≠ 0 := right_ne_zero_of_mul (a := (k:ℂ)) (by
    rw [f]; exact slitPlane_ne_zero (Or.inl (by simpa using hb)))
  dsimp only [poissonPrimitive]
  rw [← j,← f,log_ofReal_mul hk a,log_ofReal_mul hk d,add_sub_add_left_eq_sub]

theorem poisson_raw (hb : 0 < b.re) :
    (∫ k : ℝ in Ioi 0, ((k:ℂ)^2+b^2)⁻¹) = (Real.pi:ℂ) / (2*b) := by
  simpa [poissonPrimitive] using
    integral_Ioi_of_hasDerivAt_of_tendsto' (fun k _ => poisson_deriv hb k)
      (poisson_raw_int hb) (poisson_limit hb)

end Toda.Channel
