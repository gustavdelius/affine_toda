module

public import TodaFredholm.FirstResolvent
public import TodaFredholm.Derivative
public import TodaFredholm.Multiply
public import TodaFredholm.AtomUnit

/-! Differentiate at a regular point by factoring out the Birman–Schwinger
operator there. Only the middle factor in the remaining update varies. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Toda.Sector
open scoped ENNReal

variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F] [SecondCountableTopology F]
    {w : ℂ} {B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E}

theorem determinant_deriv (hw : -w ∈ B.resolventSet)
    (s : Summable (L.comp ((R B w).comp J)).singularValue)
    (u : HS (L.comp (R B w))) (v : HS ((R B w).comp J))
    {T : F →L[ℂ] F} (l : (1 + L.comp ((R B w).comp J)) * T = 1) :
    HasDerivAt (fun z => Det.detOneAdd (L.comp ((R B z).comp J)))
      (Det.detOneAdd (L.comp ((R B w).comp J)) *
        Schatten.trace ((T.comp (L.comp (R B w))).comp ((R B w).comp J))) w := by
  let D := fun z => 1 + (z-w) • R B z
  have c : ContinuousAt D w :=
    continuousAt_const.add ((continuousAt_id.sub continuousAt_const).smul (free_continuous hw))
  have d : D w = 1 := by simp [D]
  have t := sandwich_deriv (hs_left T u) v c d
  refine (t.const_mul _).congr_of_eventuallyEq ?_
  filter_upwards [free_near hw] with z hz
  refine (congrArg Det.detOneAdd (free_factor hw hz l)).trans (det_mul s ?_)
  rw [← ContinuousLinearMap.nuclearENorm_ne_top_iff_summable,
    ContinuousLinearMap.nuclearENorm_smul]
  exact ENNReal.mul_ne_top eNorm_ne_top
    (ContinuousLinearMap.nuclearENorm_ne_top_iff_summable _ |>.mpr
      (hs_product (hs_right (D z) (hs_left T u)) v))

theorem log_deriv (hw : -w ∈ B.resolventSet)
    (s : Summable (L.comp ((R B w).comp J)).singularValue)
    (u : HS (L.comp (R B w))) (v : HS ((R B w).comp J))
    {T : F →L[ℂ] F} (l : (1 + L.comp ((R B w).comp J)) * T = 1)
    (r : T * (1 + L.comp ((R B w).comp J)) = 1) :
    logDeriv (fun z => Det.detOneAdd (L.comp ((R B z).comp J))) w =
      Schatten.trace ((T.comp (L.comp (R B w))).comp ((R B w).comp J)) := by
  have n := (det_unit s).mpr (isUnit_iff_exists.mpr ⟨T, l, r⟩)
  rw [logDeriv_apply, (determinant_deriv hw s u v l).deriv, mul_div_cancel_left₀ _ n]

end Toda.Fred
