module

public import TodaSchatten.Imports

/-! The finite-rank pairing is a diagonal sum on the span of the
test vectors. Ky Fan's inequality bounds it by the nuclear gauge. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →L[ℂ] E}

omit [CompleteSpace E] in
theorem diagonal_bound {ι : Type} [Fintype ι] {e : ι → E} (he : Orthonormal ℂ e)
    (ha : A.nuclearENorm ≠ ∞) {F : E →L[ℂ] E} (hf : ‖F‖ ≤ 1) :
    ‖∑ j, ⟪e j, F (A (e j))⟫_ℂ‖ ≤ A.nuclearENorm.toReal := by
  let k := Fintype.card ι
  refine ((F.comp A).norm_sum_inner_le_kyFanGauge he he).trans ?_
  have r : (F.comp A).kyFanGauge k ≤ A.kyFanGauge k := by
    rw [ContinuousLinearMap.kyFanGauge_def,ContinuousLinearMap.kyFanGauge_def]
    apply Finset.sum_le_sum
    intro n _
    exact (F.singularValue_comp_le_left A n).trans
      (mul_le_of_le_one_left zero_le (show ‖F‖₊ ≤ 1 from hf))
  exact (NNReal.coe_le_coe.mpr r).trans
    (by simpa using ENNReal.toReal_mono ha (A.kyFanGauge_le_nuclearENorm k))

omit [CompleteSpace E] in
theorem reverse (ha : A.nuclearENorm ≠ ∞) : Heat.TraceClass A := by
  classical
  refine ⟨A.nuclearENorm.toReal,fun k x v hf => ?_⟩
  let F := ∑ i, (v i).smulRight (x i)
  let V := Submodule.span ℂ (Set.range x)
  have : FiniteDimensional ℂ V := FiniteDimensional.span_of_finite ℂ (Set.finite_range x)
  let b := stdOrthonormalBasis ℂ V
  let e := fun j => (b j).val
  have h : Orthonormal ℂ e := by
    rw [orthonormal_iff_ite]
    exact orthonormal_iff_ite.mp b.orthonormal
  have id (i : Fin k) : ∑ j, ⟪e j,x i⟫_ℂ • e j = x i := by
    let y : V := ⟨x i,Submodule.subset_span ⟨i,rfl⟩⟩
    have p := congrArg V.subtype (b.sum_repr' y)
    rw [map_sum] at p
    simp only [map_smul] at p
    exact p
  have eq : ∑ j, ⟪e j,F (A (e j))⟫_ℂ = ∑ i, v i (A (x i)) := by
    simp only [F,sum_apply,ContinuousLinearMap.smulRight_apply,
      inner_sum,inner_smul_right]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => ?_
    have p := congrArg (fun z => v i (A z)) (id i)
    simpa only [map_sum,map_smul,smul_eq_mul,mul_comm] using p
  rw [← eq]
  exact diagonal_bound h ha (F := F) hf

end Toda.Schatten
