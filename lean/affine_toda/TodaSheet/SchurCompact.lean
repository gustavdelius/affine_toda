module

public import TodaDet.Nuclear
public import TodaResolvent.RieszResolvent
public import Mathlib.Analysis.Calculus.Deriv.Slope

/-! Nuclear integral operators are compact. Meromorphic families with
range in a closed subspace stay meromorphic there, without a projection. -/
@[expose] public section
noncomputable section
namespace Toda.Schur
open Filter Topology InnerProductSpace

theorem compact {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    {A : E →L[ℂ] E} {d : ℂ} (h : Det.NuclearLimit A d) : IsCompactOperator A := by
  obtain ⟨ι,u,v,_,_,s,_⟩ := h
  refine isCompactOperator_of_tendsto s (Eventually.of_forall fun a => ?_)
  change (∑ i ∈ a, rankOne ℂ (u i) (v i)) ∈ compactOperator (RingHom.id ℂ) E E
  refine Submodule.sum_mem _ (fun i _ => ?_)
  exact (isCompactOperator_of_locallyCompactSpace_dom (innerSL ℂ (v i))).clm_comp
    (ContinuousLinearMap.toSpanSingleton ℂ (u i))

theorem diff_of_inclusion {U V : Type} [NormedAddCommGroup U] [NormedSpace ℂ U] [CompleteSpace U]
    [NormedAddCommGroup V] [NormedSpace ℂ V] (j : U →L[ℂ] V) (m : Isometry j)
    {f : ℂ → U} {z : ℂ} (h : DifferentiableAt ℂ (fun w => j (f w)) z) :
    DifferentiableAt ℂ f z := by
  have c : Cauchy (map (slope f z) (𝓝[≠] z)) := by
    rw [← m.isUniformInducing.cauchy_map_iff,map_map]
    have e : j ∘ slope f z = slope (fun w => j (f w)) z := by
      funext w
      rw [Function.comp_apply,slope_def_module,slope_def_module,map_smul,map_sub]
    rw [e]
    exact h.hasDerivAt.tendsto_slope.cauchy_map
  obtain ⟨y,t⟩ := cauchy_map_iff_exists_tendsto.mp c
  exact (hasDerivAt_iff_tendsto_slope.mpr t).differentiableAt

theorem restrict_meromorphic {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
    {R : ℂ → E →L[ℂ] E} {z : ℂ} (P : Submodule ℂ E) [CompleteSpace P]
    (p : ∀ w, ∀ r, R w r ∈ P) (h : MeromorphicAt R z) :
    MeromorphicAt (fun w => ((R w).codRestrict P (p w)).comp P.subtypeL) z := by
  let j : (P →L[ℂ] P) →L[ℂ] (P →L[ℂ] E) := ContinuousLinearMap.compL ℂ P P E P.subtypeL
  have m : Isometry j := by
    refine AddMonoidHomClass.isometry_of_norm j (fun A => ?_)
    exact le_antisymm ((j A).opNorm_le_bound (norm_nonneg _) (fun x => A.le_opNorm x))
      (A.opNorm_le_bound (norm_nonneg _) (fun x => (j A).le_opNorm x))
  obtain ⟨n,a⟩ := h
  refine ⟨n,Complex.analyticAt_iff_eventually_differentiableAt.mpr ?_⟩
  filter_upwards [a.eventually_analyticAt] with w hw
  apply diff_of_inclusion (U := P →L[ℂ] P) (V := P →L[ℂ] E) (j := j) m
  exact hw.differentiableAt.clm_comp (differentiableAt_const P.subtypeL)

end Toda.Schur
