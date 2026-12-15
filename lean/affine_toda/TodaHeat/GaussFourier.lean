module

public import TodaHeat.GaussFourierBase
public import Mathlib.Analysis.Fourier.FourierTransform

/-! The Fourier transform of the damped second moment is twice
the cube of the Laplace resolvent on the vertical line. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter MeasureTheory Set Complex FourierTransform
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {U : ℝ → E →L[ℂ] E} {c : ℝ}

theorem cubic (law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u)
    (h : IntegrableOn (fun t => (Real.exp (-c*t) : ℂ) • U t) (Ioi 0)) (y : ℝ) :
    𝓕 ((Ioi (0:ℝ)).indicator (fun t => ((Real.exp (-c*t)*t^2:ℝ):ℂ) • U t)) y =
      (2:ℂ) • (∫ t in Ioi (0:ℝ), exp (-((c:ℂ)+2*Real.pi*I*y)*t) • U t)^3 := by
  let z := (c:ℂ)+2*Real.pi*I*y
  let V (t : ℝ) := exp (-z*t) • U t
  let p (t : ℝ) := exp (↑(-2*Real.pi*t*y) * I)
  have m (t u : ℝ) (ht : 0 < t) (hu : 0 < u) : V (t+u) = V t * V u := by
    unfold V
    rw [law t u ht hu,ofReal_add,mul_add,exp_add,smul_mul_assoc,mul_smul_comm,smul_smul]
  have e (t : ℝ) : V t = p t • ((Real.exp (-c*t) : ℂ) • U t) := by
    unfold V p
    rw [smul_smul,ofReal_exp,← exp_add]
    unfold z
    push_cast
    ring_nf
  have i : IntegrableOn V (Ioi 0) := by
    have a : Continuous p := by unfold p; fun_prop
    rw [show V = fun t => p t • ((Real.exp (-c*t) : ℂ) • U t) from funext e]
    refine Integrable.mono' (Integrable.norm h)
      (a.aestronglyMeasurable.smul h.aestronglyMeasurable) ?_
    filter_upwards with t
    have b : ‖p t‖ = 1 := by simp [p,norm_exp]
    rw [norm_smul,b,one_mul]
  rw [Real.fourier_real_eq_integral_exp_smul]
  trans ∫ t in Ioi (0:ℝ), t^2 • V t
  · rw [← integral_indicator measurableSet_Ioi]
    apply integral_congr_ae
    filter_upwards with t
    by_cases ht : t ∈ Ioi (0:ℝ)
    · rw [indicator_of_mem ht,indicator_of_mem ht,e,← Complex.coe_smul (t^2),
        ofReal_mul (Real.exp (-c*t)) (t^2),
        smul_smul,smul_smul,smul_smul]
      unfold p
      ring_nf
    · rw [indicator_of_notMem ht,indicator_of_notMem ht,smul_zero]
  · rw [(second_moment m i).2,← Complex.coe_smul,ofReal_ofNat]

end Toda.Gauss
