import PlanePair
import TauCeti.Analysis.OperatorIdeal.Nuclear.Basic
import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.MeasureTheory.Measure.SeparableMeasure
open Filter Topology ContinuousLinearMap MeasureTheory InnerProductSpace
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H X I : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

theorem nuclear_ball :
    Convex ℝ {T : H →L[ℂ] H | T.nuclearENorm ≤ 1} := by
  intro A ha B hb a b ha' hb' he
  change A.nuclearENorm ≤ 1 at ha
  change B.nuclearENorm ≤ 1 at hb
  change (a • A + b • B).nuclearENorm ≤ 1
  rw [← Complex.coe_smul,← Complex.coe_smul b]
  refine (nuclearENorm_add_le _ _).trans ?_
  rw [nuclearENorm_smul,nuclearENorm_smul]
  refine (add_le_add (mul_le_mul_of_nonneg_left ha zero_le) (mul_le_mul_of_nonneg_left hb zero_le)).trans ?_
  rw [mul_one,mul_one,← ofReal_norm,← ofReal_norm,Complex.norm_real,Complex.norm_real,
    Real.norm_eq_abs,Real.norm_eq_abs,abs_of_nonneg ha',abs_of_nonneg hb',← ENNReal.ofReal_add ha' hb',he,ENNReal.ofReal_one]

namespace Pair
variable (F : Pair μ H)

theorem nuclear : F.op.nuclearENorm ≤ 1 := by
  have hc : IsClosed {T : H →L[ℂ] H | T.nuclearENorm ≤ 1} :=
    (lowerSemicontinuous_nuclearENorm (𝕜 := ℂ) (E := H) (F := H)).isClosed_preimage 1
  apply (nuclear_ball (H := H)).integral_mem hc _ F.int_rank
  refine Eventually.of_forall fun p => ?_
  change (rankOne ℂ (F.u p) (F.v p)).nuclearENorm ≤ 1
  rw [rankOne_def,nuclearENorm_smulRight,← ofReal_norm,← ofReal_norm,
    innerSL_apply_norm]
  simpa using mul_le_mul (ENNReal.ofReal_le_ofReal (F.vb p))
    (ENNReal.ofReal_le_ofReal (F.ub p)) zero_le zero_le

theorem nuclear_power (n : ℕ) : (F.op^(n+1)).nuclearENorm < ∞ := by
  have h := (F.op^n).nuclearENorm_comp_comp_le F.op (1 : H →L[ℂ] H)
  rw [pow_succ]
  have h' : (F.op^n * F.op).nuclearENorm ≤ ‖F.op^n‖ₑ * F.op.nuclearENorm *
      ‖(1 : H →L[ℂ] H)‖ₑ := by simpa only [← ContinuousLinearMap.mul_def, mul_one] using h
  exact h'.trans_lt (ENNReal.mul_lt_top (ENNReal.mul_lt_top eNorm_lt_top
    (F.nuclear.trans_lt ENNReal.one_lt_top)) eNorm_lt_top)

theorem element (A : H →L[ℂ] H) (x y : H) :
    inner ℂ y ((A * F.op) x) =
      ∫ p, inner ℂ (F.v p) x * inner ℂ y (A (F.u p)) ∂μ := by
  change inner ℂ y (A (F.op x)) = _
  rw [apply_op,← A.integral_comp_comm (F.int_vec x),
    ← integral_inner (A.integrable_comp (F.int_vec x))]
  simp only [map_smul,inner_smul_right]

end Pair
end Toda.Transfer
