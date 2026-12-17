module

public import TodaSchatten.Compact

/-! The bounded finite-rank test is invariant under a change to an
equivalent norm. The test operator transforms in the opposite direction. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

variable {E F : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup F] [NormedSpace ℂ F]
variable {A : E →L[ℂ] E} (e : E ≃L[ℂ] F)

theorem transport (ha : Heat.TraceClass A) :
    Heat.TraceClass (e.conjContinuousAlgEquiv A) := by
  let g := e.symm.conjContinuousAlgEquiv.toContinuousLinearEquiv.toContinuousLinearMap
  obtain ⟨C,b⟩ := scaled_tests ha (‖g‖+1) (by positivity)
  refine ⟨C, fun k x v h => ?_⟩
  let B := ∑ i, (v i).smulRight (x i)
  have q : ∑ i, ((v i).comp e.toContinuousLinearMap).smulRight (e.symm (x i)) = g B := by
    ext1 y
    change _ = e.symm (B (e y))
    simp only [B,sum_apply,ContinuousLinearMap.smulRight_apply,ContinuousLinearMap.comp_apply,
      ContinuousLinearEquiv.coe_coe,map_sum,map_smul]
  exact b (Fin k) (fun i => e.symm (x i)) (fun i => (v i).comp e.toContinuousLinearMap)
    (by rw [q]; exact (g.le_opNorm B).trans ((mul_le_of_le_one_right (norm_nonneg _) h).trans
      (le_add_of_nonneg_right zero_le_one)))

theorem transport_iff : Heat.TraceClass (e.conjContinuousAlgEquiv A) ↔ Heat.TraceClass A := by
  refine ⟨fun h => ?_,transport e⟩
  have a := transport e.symm h
  rw [← ContinuousLinearEquiv.symm_conjContinuousAlgEquiv,ContinuousAlgEquiv.symm_apply_apply] at a
  exact a

end Toda.Schatten
