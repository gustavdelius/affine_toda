module

public import TodaSchatten.Series
public import TodaSchatten.Equivalence

/-! A Schmidt expansion gives a common trace limit. The partial trace
functionals may be taken in any equivalent Banach model. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →L[ℂ] E}

theorem hilbert_limit (ha : Heat.TraceClass A) :
    ∃ l : ℂ, ∀ P : Heat.PartialTrace E, Tendsto (fun n => P.tr n A) atTop (𝓝 l) := by
  obtain ⟨ι,u,v,σ,_,p,q,r,_,s,_⟩ := (compact ha).exists_orthonormal_hasSum_rankOne
  obtain ⟨C,b⟩ := schmidt_bound (σ := σ) ha p q s
  let x := fun i => (σ i : ℂ) • v i
  let w := fun i => innerSL ℂ (u i)
  have d : Summable fun i => ‖w i‖ * ‖x i‖ := by
    simp only [w,x,innerSL_apply_norm,p.norm_eq_one,q.norm_eq_one,norm_smul,
      Complex.norm_real,Real.norm_of_nonneg (r _).le,one_mul,mul_one]
    exact summable_of_sum_le (fun i => (r i).le) b
  have t : HasSum (fun i => (w i).smulRight (x i)) A := by
    have z : (fun i => (w i).smulRight (x i)) = (fun i => (σ i : ℂ) • rankOne ℂ (v i) (u i)) := by
      funext i
      ext1 y
      simp only [x,w,rankOne_def,smul_apply,ContinuousLinearMap.smulRight_apply]
      exact smul_comm _ _ _
    rw [z]
    exact s
  exact ⟨_,series_limit t d⟩

variable {X : Type} [NormedAddCommGroup X] [NormedSpace ℂ X] (e : X ≃L[ℂ] E)

def push (P : Heat.PartialTrace X) : Heat.PartialTrace E where
  p n := e.conjContinuousAlgEquiv (P.p n)
  tr n := (P.tr n).comp e.conjContinuousAlgEquiv.symm.toContinuousLinearEquiv.toContinuousLinearMap
  bound := by
    obtain ⟨C,c,b⟩ := P.bound
    let g := e.conjContinuousAlgEquiv.toContinuousLinearEquiv.toContinuousLinearMap
    exact ⟨‖g‖*C,mul_nonneg (norm_nonneg g) c,fun n => (g.le_opNorm (P.p n)).trans
      (mul_le_mul_of_nonneg_left (b n) (norm_nonneg g))⟩
  strong x := by
    simpa only [ContinuousLinearEquiv.conjContinuousAlgEquiv_apply_apply,Function.comp_def,ContinuousLinearEquiv.apply_symm_apply] using
      (e.continuous.continuousAt.tendsto.comp (P.strong (e.symm x)))
  rank n y w := by
    change P.tr n (e.conjContinuousAlgEquiv.symm (w.smulRight y)) = _
    have t : e.conjContinuousAlgEquiv.symm (w.smulRight y) =
        (w.comp e.toContinuousLinearMap).smulRight (e.symm y) := by
      ext1 x
      exact map_smul e.symm (w (e x)) y
    rw [t,P.rank]
    rfl

include e in
theorem common_limit {B : X →L[ℂ] X} (ha : Heat.TraceClass B) :
    ∃ l : ℂ, ∀ P : Heat.PartialTrace X, Tendsto (fun n => P.tr n B) atTop (𝓝 l) := by
  obtain ⟨l,h⟩ := hilbert_limit (transport e ha)
  refine ⟨l,fun P => ?_⟩
  have a := h (push e P)
  change Tendsto (fun n => P.tr n (e.conjContinuousAlgEquiv.symm (e.conjContinuousAlgEquiv B)))
    atTop (𝓝 l) at a
  simpa only [ContinuousAlgEquiv.symm_apply_apply] using a

end Toda.Schatten
