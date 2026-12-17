import ConeRadius
import Mathlib.Analysis.Convex.Integral
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {X : Type} {T : H →L[ℂ] H} {r s : ℝ}
open InnerProductSpace
variable [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

structure Pair (μ : Measure X) (H : Type) [NormedAddCommGroup H] [InnerProductSpace ℂ H] where
  u : X → H
  v : X → H
  um : AEStronglyMeasurable u μ
  vm : AEStronglyMeasurable v μ
  ub : ∀ p, ‖u p‖ ≤ 1
  vb : ∀ p, ‖v p‖ ≤ 1

namespace Pair
variable (F : Pair μ H)

def op : H →L[ℂ] H := ∫ p, rankOne ℂ (F.u p) (F.v p) ∂μ

omit [CompleteSpace H] in
theorem int_rank : Integrable (fun p => rankOne ℂ (F.u p) (F.v p)) μ := by
  have h : Continuous (fun a : H × H => rankOne ℂ a.1 a.2) :=
    ((smulRightL ℂ H H).continuous.comp ((innerSL ℂ (E := H)).continuous.comp continuous_snd)).clm_apply continuous_fst
  have hm : AEStronglyMeasurable (fun p => rankOne ℂ (F.u p) (F.v p)) μ :=
    Continuous.comp_aestronglyMeasurable₂ (g := fun x y : H => rankOne ℂ x y) h F.um F.vm
  refine (integrable_const (1:ℝ)).mono' hm
    (Eventually.of_forall fun p => ?_)
  rw [norm_rankOne]
  exact (mul_le_of_le_one_left (norm_nonneg _) (F.ub _)).trans (F.vb _)

theorem compact : IsCompactOperator F.op := by
  let K := (compactOperator (RingHom.id ℂ) H H).restrictScalars ℝ
  apply K.convex.integral_mem isClosed_setOfPred_isCompactOperator _ F.int_rank
  refine Eventually.of_forall fun p => ?_
  exact (isCompactOperator_of_locallyCompactSpace_rng
    (toSpanSingleton ℂ (F.u p))).comp_clm (innerSL ℂ (F.v p))

omit [CompleteSpace H] in
theorem int_vec (x : H) :
    Integrable (fun p => inner ℂ (F.v p) x • F.u p) μ := by
  exact (ContinuousLinearMap.apply ℂ H x).integrable_comp F.int_rank

omit [CompleteSpace H] in
theorem apply_op (x : H) : F.op x = ∫ p, inner ℂ (F.v p) x • F.u p ∂μ :=
  ContinuousLinearMap.integral_apply F.int_rank x

omit [CompleteSpace H] in
theorem int_scalar (x y : H) :
    Integrable (fun p => inner ℂ (F.v p) x * inner ℂ y (F.u p)) μ := by
  simpa only [Function.comp_def, innerSL_apply_apply,inner_smul_right] using
    (innerSL ℂ y).integrable_comp (F.int_vec x)

theorem matrix_element (x y : H) :
    inner ℂ y (F.op x) = ∫ p, inner ℂ (F.v p) x * inner ℂ y (F.u p) ∂μ := by
  rw [apply_op,← integral_inner (F.int_vec x)]
  simp only [inner_smul_right]

end Pair
end Toda.Transfer
