module

public import TodaHeat.LaplaceTracePlane
public import Mathlib.Order.Filter.AtTopBot.CountablyGenerated

/-! Pull finite orthogonal projections back through an equivalence.
Their associated partial traces are exactly finite diagonal sums. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

variable {E F : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F]
variable {ι : Type} (e : E ≃L[ℂ] F) (b : HilbertBasis ι ℂ F)

def cut (s : Finset ι) : E →L[ℂ] E :=
  ∑ i ∈ s, ((innerSL ℂ (b i)).comp e.toContinuousLinearMap).smulRight (e.symm (b i))

theorem cut_apply (s : Finset ι) (x : E) :
    cut e b s x = e.symm (Feature.proj b s (e x)) := by
  simp only [cut,Feature.proj_eq,sum_apply,ContinuousLinearMap.smulRight_apply,
    ContinuousLinearMap.comp_apply,innerSL_apply_apply,map_sum,map_smul,ContinuousLinearEquiv.coe_coe]

theorem cut_bound (s : Finset ι) :
    ‖cut e b s‖ ≤ ‖e.symm.toContinuousLinearMap‖ * ‖e.toContinuousLinearMap‖ := by
  refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun x => ?_
  rw [cut_apply,mul_assoc]
  exact (e.symm.toContinuousLinearMap.le_opNorm _).trans (mul_le_mul_of_nonneg_left
    ((Feature.proj_norm b s (e x)).trans (e.toContinuousLinearMap.le_opNorm x)) (norm_nonneg _))

def diagonal (s : Finset ι) : (E →L[ℂ] E) →L[ℂ] ℂ :=
  ∑ i ∈ s, ((innerSL ℂ (b i)).comp e.toContinuousLinearMap).comp
    (ContinuousLinearMap.apply ℂ E (e.symm (b i)))

theorem diagonal_apply (s : Finset ι) (A : E →L[ℂ] E) :
    diagonal e b s A = ∑ i ∈ s, ⟪b i, e.conjContinuousAlgEquiv A (b i)⟫_ℂ := by
  simp only [diagonal,sum_apply,ContinuousLinearMap.comp_apply,ContinuousLinearMap.apply_apply,
    ContinuousLinearEquiv.coe_coe,innerSL_apply_apply,ContinuousLinearEquiv.conjContinuousAlgEquiv_apply_apply]

theorem diagonal_rank (s : Finset ι) (x : E) (v : E →L[ℂ] ℂ) :
    diagonal e b s (v.smulRight x) = v (cut e b s x) := by
  simp only [diagonal,cut,sum_apply,ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.apply_apply,ContinuousLinearMap.smulRight_apply,
    map_sum,map_smul,smul_eq_mul]
  exact Finset.sum_congr rfl fun _ _ => mul_comm _ _

def observation {s : ℕ → Finset ι} (d : Tendsto s atTop atTop) : Heat.PartialTrace E where
  p n := cut e b (s n)
  tr n := diagonal e b (s n)
  bound := ⟨_,mul_nonneg (norm_nonneg _) (norm_nonneg _),fun _ => cut_bound e b _⟩
  strong x := by
    simp_rw [cut_apply]
    simpa only [Function.comp_def,ContinuousLinearEquiv.symm_apply_apply] using
      (e.symm.continuous.continuousAt.tendsto.comp ((Feature.proj_limit b (e x)).comp d))
  rank n := diagonal_rank e b (s n)

theorem basis_trace [SecondCountableTopology F] {A : E →L[ℂ] E} {l : ℂ}
    (p : ∀ P : Heat.PartialTrace E, Tendsto (fun n => P.tr n A) atTop (𝓝 l)) :
    HasSum (fun i => ⟪b i,e.conjContinuousAlgEquiv A (b i)⟫_ℂ) l := by
  classical
  have := Det.basis_countable b
  change Tendsto (fun s : Finset ι => ∑ i ∈ s, ⟪b i,e.conjContinuousAlgEquiv A (b i)⟫_ℂ)
    atTop (𝓝 l)
  apply tendsto_iff_seq_tendsto.mpr
  intro s d
  simp only [Function.comp_def,← diagonal_apply]
  exact p (observation e b d)

end Toda.Schatten
