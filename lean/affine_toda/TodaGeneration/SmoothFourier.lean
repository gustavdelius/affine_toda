module

public import TodaGeneration.SmoothMoment

/-! Fourier transform of the first positive-time moment of a heat orbit. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Laplace (ν)
open scoped FourierTransform RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]
  {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω c M : ℝ}

omit [SMulCommClass ℂ ℝ E] [CompleteSpace E] in
theorem real_fourier (f : ℝ → E) (y : ℝ) :
    𝓕 f y = ∫ t : ℝ, exp (↑(-2 * Real.pi * t * y) * I) • f t := by
  rw [Real.fourier_real_eq_integral_exp_smul]
  have e : NormedSpace.complexToReal (E := E) = inferInstanceAs (NormedSpace ℝ E) :=
    NormedSpace.restrictScalars_eq ℝ ℂ
  simp +instances only [e]

def timeWeight (c t : ℝ) : ℂ := t * exp (-(c:ℂ)*t)
def orbit (U : ℝ → E →L[ℂ] E) (c : ℝ) (f : E) :=
  (Ioi 0).indicator (fun t => timeWeight c t • U t f)

omit [CompleteSpace E] [SMulCommClass ℂ ℝ E] in
theorem orbit_int (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t))
    (hc : ω < c) (f : E) : Integrable (orbit U c f) := by
  have i := moment_int u g (z := (c:ℂ)) hc f
  have e : (fun t : ℝ => timeWeight c t • U t f) =
      fun t : ℝ => t • (exp (-(c:ℂ)*t) • U t f) := by
    funext t
    rw [timeWeight,mul_smul]
    exact (RCLike.real_smul_eq_coe_smul (K := ℂ) t _).symm
  unfold orbit
  rw [e]
  exact (integrable_indicator_iff measurableSet_Ioi).mpr i

omit [SMulCommClass ℂ ℝ E] in
theorem orbit_transform (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t))
    (hc : ω < c) (f : E) (y : ℝ) :
    𝓕 (orbit U c f) y = lap U (Heat.line c y) (lap U (Heat.line c y) f) := by
  have hz : ω < (Heat.line c y).re := by rwa [Heat.line_re]
  rw [real_fourier,← lap_squared u g hz,← integral_indicator measurableSet_Ioi]
  apply integral_congr_ae
  filter_upwards with t
  by_cases ht : t ∈ Ioi (0:ℝ)
  · rw [orbit,indicator_of_mem ht,indicator_of_mem ht,timeWeight,RCLike.real_smul_eq_coe_smul (K := ℂ) t,
      RCLike.ofReal_eq_complex_ofReal,smul_smul,smul_smul,mul_left_comm,← exp_add]
    unfold Heat.line
    push_cast
    ring_nf
  · rw [orbit,indicator_of_notMem ht,indicator_of_notMem ht,smul_zero]

end Toda.Generation
