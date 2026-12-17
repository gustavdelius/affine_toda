module

public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.MeasureTheory.Group.Integral
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.Normed.Operator.Mul
public import Mathlib.Analysis.Complex.RealDeriv

/-! Translate the Laplace integral along a positive-time semigroup and
record commutation of the resolvent with every nonnegative time. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set Complex
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem translate_tail (g : ℝ → E) (t : ℝ) :
    (∫ x in Ioi t, g x) = ∫ x in Ioi (0:ℝ), g (t+x) := by
  rw [← integral_indicator measurableSet_Ioi,← integral_indicator measurableSet_Ioi]
  rw [← integral_add_left_eq_self (μ := volume) (f := (Ioi t).indicator g) (g := t)]
  apply integral_congr_ae
  filter_upwards with x
  simp [indicator]

variable [NormedSpace ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]
  {U : ℝ → E →L[ℂ] E} {z : ℂ}

def weightedOp (U : ℝ → E →L[ℂ] E) (z : ℂ) (t : ℝ) := exp (-z*t) • U t
def lapOp (U : ℝ → E →L[ℂ] E) (z : ℂ) := ∫ t in Ioi (0:ℝ), weightedOp U z t

variable (law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u) (e : U 0 = 1)
  (i : IntegrableOn (weightedOp U z) (Ioi 0))

omit [CompleteSpace E] in
theorem vector_integral (i : IntegrableOn (weightedOp U z) (Ioi 0)) (f : E) :
    IntegrableOn (fun t => weightedOp U z t f) (Ioi 0) ∧
    lapOp U z f = ∫ t in Ioi (0:ℝ), weightedOp U z t f :=
  ⟨(ContinuousLinearMap.apply ℂ E f).integrable_comp i,ContinuousLinearMap.integral_apply i _⟩

include law e i
theorem lap_commute (f : E) {t : ℝ} (ht : 0 ≤ t) :
    U t (lapOp U z f) = lapOp U z (U t f) := by
  rcases ht.eq_or_lt with p|p
  · simp [← p,e]
  obtain ⟨j,r⟩ := vector_integral i f
  rw [r,← (U t).integral_comp_comm j,(vector_integral i (U t f)).2]
  refine setIntegral_congr_fun measurableSet_Ioi fun u hu => ?_
  have h : U t * U u = U u * U t := by
    rw [← law t u p hu,← law u t hu p,add_comm]
  change U t (exp (-z*u) • U u f) = exp (-z*u) • U u (U t f)
  rw [map_smul]
  exact congrArg (exp (-z*u) • ·) (congrArg (fun L : E →L[ℂ] E => L f) h)

theorem lap_shift (f : E) {t : ℝ} (ht : 0 ≤ t) :
    U t (lapOp U z f) = exp (z*t) •
      (lapOp U z f - ∫ x in (0:ℝ)..t, weightedOp U z x f) := by
  rcases ht.eq_or_lt with p|p
  · simp [← p,e]
  obtain ⟨j,r⟩ := vector_integral i f
  rw [r,← (U t).integral_comp_comm j,← intervalIntegral.integral_Ioi_sub_Ioi j p.le,
    sub_sub_cancel,translate_tail _ t,← integral_smul]
  refine setIntegral_congr_fun (measurableSet_Ioi (a := (0:ℝ))) fun u hu => ?_
  change U t (exp (-z*u) • U u f) = exp (z*t) • exp (-z*↑(t+u)) • U (t+u) f
  rw [map_smul,smul_smul,← exp_add,ofReal_add,show z*t + -z*((t:ℂ)+(u:ℂ)) = -z*u by ring,
    law t u p hu]
  rfl

end Toda.Heat
