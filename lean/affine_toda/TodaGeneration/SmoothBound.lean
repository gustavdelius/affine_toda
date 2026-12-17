module

public import TodaGeneration.Base
public import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
public import Mathlib.Analysis.Fourier.Inversion

/-! An integrable frequency envelope gives an operator-norm modulus.
The vector Fourier amplitudes may depend on each individual input. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open scoped FourierTransform

def frequencyBound (M y : ℝ) : ℝ := (M / (1+|y|)) ^ 2

theorem bound_int (M : ℝ) : Integrable (frequencyBound M) := by
  have i : Integrable (fun y : ℝ => (1+‖y‖) ^ (-(2:ℝ))) :=
    integrable_one_add_norm (by norm_num)
  refine (i.const_mul (M^2)).congr (Eventually.of_forall fun y => ?_)
  change M^2 * (1+‖y‖) ^ (-(2:ℝ)) = _
  rw [Real.norm_eq_abs,Real.rpow_neg (by positivity),Real.rpow_two,frequencyBound,
    div_pow,div_eq_mul_inv]

def phase (t y : ℝ) := exp (↑(-2*Real.pi*y*(-t)) * I)
def modulus (M t s y : ℝ) := ‖phase s y - phase t y‖ * frequencyBound M y

theorem phase_norm (t y : ℝ) : ‖phase t y‖ = 1 := by simp [phase,norm_exp]

theorem phase_diff (M t s y : ℝ) : ‖modulus M t s y‖ ≤ 2 * frequencyBound M y := by
  have n : 0 ≤ frequencyBound M y := sq_nonneg _
  rw [modulus,Real.norm_eq_abs,abs_of_nonneg (mul_nonneg (norm_nonneg _) n)]
  refine mul_le_mul_of_nonneg_right ((norm_sub_le _ _).trans ?_) n
  rw [phase_norm,phase_norm]
  norm_num

theorem modulus_meas (M t s : ℝ) : AEStronglyMeasurable (modulus M t s) volume := by
  have c : Continuous (fun y => ‖phase s y - phase t y‖) := by unfold phase; fun_prop
  exact c.aestronglyMeasurable.mul (bound_int M).1

theorem modulus_int (M t s : ℝ) : Integrable (modulus M t s) :=
  ((bound_int M).const_mul 2).mono' (modulus_meas M t s)
    (Eventually.of_forall (phase_diff M t s))

theorem modulus_zero (M t : ℝ) :
    Tendsto (fun s => ∫ y, modulus M t s y) (𝓝 t) (𝓝 0) := by
  have h : ContinuousAt (fun s => ∫ y, modulus M t s y) t := by
    refine continuousAt_of_dominated (Eventually.of_forall (modulus_meas M t))
      (Eventually.of_forall fun s => Eventually.of_forall (phase_diff M t s))
      ((bound_int M).const_mul 2) (Eventually.of_forall fun y => ?_)
    unfold modulus phase
    fun_prop
  have q : (∫ y, modulus M t t y) = 0 := by simp [modulus]
  exact q ▸ h.tendsto

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

theorem fourier_bound {M : ℝ} {F : ℝ → E} (i : Integrable F) (x : E)
    (b : ∀ y, ‖F y‖ ≤ frequencyBound M y * ‖x‖) (s t : ℝ) :
    ‖𝓕 F (-s) - 𝓕 F (-t)‖ ≤ (∫ y, modulus M t s y) * ‖x‖ := by
  let := NormedSpace.restrictScalars ℝ ℂ E
  have j (a : ℝ) : Integrable (fun y => phase a y • F y) := by
    have c : Continuous (phase a) := by unfold phase; fun_prop
    refine i.norm.mono' (c.aestronglyMeasurable.smul i.1) (Eventually.of_forall fun y => ?_)
    rw [norm_smul,phase_norm,one_mul]
  rw [Real.fourier_real_eq_integral_exp_smul,Real.fourier_real_eq_integral_exp_smul]
  change ‖(∫ y, phase s y • F y) - ∫ y, phase t y • F y‖ ≤ _
  rw [← integral_sub (j s) (j t),← integral_mul_const]
  refine norm_integral_le_of_norm_le ((modulus_int M t s).mul_const ‖x‖)
    (Eventually.of_forall fun y => ?_)
  rw [← sub_smul,norm_smul,modulus,mul_assoc]
  exact mul_le_mul_of_nonneg_left (b y) (norm_nonneg _)

theorem norm_of_fourier {M : ℝ} {U : ℝ → E →L[ℂ] E} {F : E → ℝ → E}
    (i : ∀ x, Integrable (F x))
    (b : ∀ x y, ‖F x y‖ ≤ frequencyBound M y * ‖x‖)
    (p : ∀ t : ℝ, 0 < t → ∀ x, U t x = 𝓕 (F x) (-t)) :
    ContinuousOn U (Ioi 0) := by
  intro t ht
  apply tendsto_iff_norm_sub_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    ?_ ((modulus_zero M t).mono_left nhdsWithin_le_nhds)
  filter_upwards [self_mem_nhdsWithin] with s hs
  have a : 0 ≤ ∫ y, modulus M t s y :=
    integral_nonneg fun _ => mul_nonneg (norm_nonneg _) (sq_nonneg _)
  refine ContinuousLinearMap.opNorm_le_bound _ a fun x => ?_
  rw [sub_apply,p s hs,p t ht]
  exact fourier_bound (i x) x (b x) s t

end Toda.Generation
