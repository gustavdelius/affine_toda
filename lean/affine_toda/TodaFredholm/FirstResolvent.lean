module

public import TodaWell.Result
public import TodaFredholm.Hilbert

/-! Transport the two Hilbert–Schmidt factors and the trace-class
Birman–Schwinger operator from a single free resolvent point. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Toda.Sector
open scoped ENNReal

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    {w z : ℂ} {B : E →ₗ.[ℂ] E}

theorem free_continuous (hw : -w ∈ B.resolventSet) : ContinuousAt (R B) w :=
  (deriv_R hw).continuousAt

theorem free_near (hw : -w ∈ B.resolventSet) : ∀ᶠ z in 𝓝 w, -z ∈ B.resolventSet :=
  continuous_neg.continuousAt.eventually (B.isOpen_resolventSet.mem_nhds hw)

omit [CompleteSpace E] in
theorem free_left (hw : -w ∈ B.resolventSet) (hz : -z ∈ B.resolventSet) :
    (1 + (z-w) • R B z) * R B w = R B z := by
  rw [add_mul, one_mul, smul_mul_assoc, ← shift_pair hz hw]
  abel

omit [CompleteSpace E] in
theorem free_right (hw : -w ∈ B.resolventSet) (hz : -z ∈ B.resolventSet) :
    R B w * (1 + (z-w) • R B z) = R B z := by
  have r := shift_pair hw hz
  rw [← neg_sub z w, neg_smul] at r
  rw [mul_add, mul_one, mul_smul_comm, ← neg_neg ((z-w) • (R B w * R B z)), ← r]
  abel

omit [CompleteSpace E] in
theorem free_step (hw : -w ∈ B.resolventSet) (hz : -z ∈ B.resolventSet) :
    R B z - R B w = (z-w) • ((R B w).comp ((1 + (z-w) • R B z).comp (R B w))) := by
  change R B z - R B w = (z-w) • (R B w * ((1 + (z-w) • R B z) * R B w))
  rw [← mul_assoc, free_right hw hz, shift_pair hz hw]

variable {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
    {L : E →L[ℂ] F} {J : F →L[ℂ] E}

theorem transport (hw : -w ∈ B.resolventSet) (hz : -z ∈ B.resolventSet)
    (s : Summable (L.comp ((R B w).comp J)).singularValue)
    (u : HS (L.comp (R B w))) (v : HS ((R B w).comp J)) :
    Summable (L.comp ((R B z).comp J)).singularValue ∧
      HS (L.comp (R B z)) ∧ HS ((R B z).comp J) := by
  have uz : HS (L.comp (R B z)) := by
    rw [← free_right hw hz, ContinuousLinearMap.mul_def, ← ContinuousLinearMap.comp_assoc]
    exact hs_right (1 + (z-w) • R B z) u
  have vz : HS ((R B z).comp J) := by
    rw [← free_left hw hz, ContinuousLinearMap.mul_def, ContinuousLinearMap.comp_assoc]
    exact hs_left (1 + (z-w) • R B z) v
  refine ⟨?_, uz, vz⟩
  have e : L.comp ((R B z).comp J) = L.comp ((R B w).comp J) +
      (z-w) • ((L.comp (R B z)).comp ((R B w).comp J)) := by
    apply sub_eq_iff_eq_add'.mp
    ext1 x
    simpa only [ContinuousLinearMap.comp_apply, sub_apply,
      smul_apply, map_sub, map_smul] using!
      congrArg (fun T : E →L[ℂ] E => L (T (J x))) (shift_pair hz hw)
  rw [e, ← ContinuousLinearMap.nuclearENorm_ne_top_iff_summable]
  refine ne_top_of_le_ne_top (ENNReal.add_ne_top.mpr ⟨
    (ContinuousLinearMap.nuclearENorm_ne_top_iff_summable _ |>.mpr s), ?_⟩)
    (ContinuousLinearMap.nuclearENorm_add_le _ _)
  rw [ContinuousLinearMap.nuclearENorm_smul]
  exact ENNReal.mul_ne_top eNorm_ne_top
    (ContinuousLinearMap.nuclearENorm_ne_top_iff_summable _ |>.mpr (hs_product uz v))

omit [CompleteSpace E] [CompleteSpace F] in
theorem free_factor (hw : -w ∈ B.resolventSet) (hz : -z ∈ B.resolventSet)
    {T : F →L[ℂ] F} (l : (1 + L.comp ((R B w).comp J)) * T = 1) :
    L.comp ((R B z).comp J) = L.comp ((R B w).comp J) +
      (1 + L.comp ((R B w).comp J)).comp ((z-w) •
        (((T.comp (L.comp (R B w))).comp (1 + (z-w) • R B z)).comp ((R B w).comp J))) := by
  ext1 x
  let y := L (R B w ((1 + (z-w) • R B z) (R B w (J x))))
  have h : (1 + L.comp ((R B w).comp J)) (T y) = y := DFunLike.congr_fun l y
  change L (R B z (J x)) = L (R B w (J x)) +
    (1 + L.comp ((R B w).comp J)) ((z-w) • T y)
  rw [map_smul, h]
  apply sub_eq_iff_eq_add'.mp
  rw [← map_sub, ← sub_apply, free_step hw hz,
    smul_apply, map_smul]
  rfl

end Toda.Fred
