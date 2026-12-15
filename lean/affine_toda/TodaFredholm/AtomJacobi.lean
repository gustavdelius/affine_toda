module

public import TodaFredholm.Linearize
public import TodaFredholm.AtomUnit
public import Mathlib.Analysis.Calculus.LogDeriv

/-! Jacobi's formula along an arbitrary trace-class direction at any regular point. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Toda.Det
open Toda.Schatten (trace trace_of_summable)
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E] {A B T : E →L[ℂ] E} {w : ℂ}

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem jacobi_factor (l : (1 + A) * T = 1) (B : E →L[ℂ] E) (z : ℂ) :
    A + z • B = A + (1 + A).comp (z • T.comp B) := by
  rw [← ContinuousLinearMap.mul_def,← ContinuousLinearMap.mul_def,
    mul_smul_comm,← mul_assoc,l,one_mul]

theorem jacobi_deriv (ha : Summable A.singularValue) (hb : Summable B.singularValue)
    (l : (1 + A) * T = 1) (w : ℂ) :
    HasDerivAt (fun z : ℂ => detOneAdd (A + (z-w) • B))
      (detOneAdd A * trace (T.comp B)) w := by
  have q : Summable (T.comp B).singularValue := by
    have n := (-(T.comp B)).nuclearENorm_ne_top_iff_summable.mpr (neg_comp_class hb T)
    rw [ContinuousLinearMap.nuclearENorm_neg] at n
    exact (T.comp B).nuclearENorm_ne_top_iff_summable.mp n
  have t := first_deriv (H := fun _ => T.comp B) (w := w)
    (g := fun _ => (T.comp B).nuclearENorm.toReal)
    (fun _ => q) (fun _ => le_rfl) continuousAt_const continuousAt_const
  refine (t.const_mul (detOneAdd A)).congr_of_eventuallyEq ?_
  filter_upwards with z
  have k := (Sector.trace_smul (z-w) (trace_of_summable q)).singular
  exact (congrArg detOneAdd (jacobi_factor l B (z-w))).trans (det_mul ha k)

theorem jacobi (ha : Summable A.singularValue) (hb : Summable B.singularValue)
    (l : (1 + A) * T = 1) (r : T * (1 + A) = 1) (w : ℂ) :
    logDeriv (fun z : ℂ => detOneAdd (A + (z-w) • B)) w = trace (T.comp B) := by
  have n := (det_unit ha).mpr (isUnit_iff_exists.mpr ⟨T,l,r⟩)
  rw [logDeriv_apply,(jacobi_deriv ha hb l w).deriv,sub_self,zero_smul,add_zero,
    mul_div_cancel_left₀ _ n]

end Toda.Fred
