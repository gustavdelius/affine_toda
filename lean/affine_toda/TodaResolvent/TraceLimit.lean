module

public import TodaResolvent.Trace
public import Mathlib.Topology.Compactification.OnePoint.Basic
public import Mathlib.Topology.ContinuousMap.Compact

/-! A complete trace model from finite observations. Its norm controls both
the operator and all the partial traces. It need not be a two-sided ideal. -/
@[expose] public section
noncomputable section
namespace Toda.Trace
open Filter Topology OnePoint
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  (p : ℕ → (E →L[ℂ] E) →L[ℂ] ℂ)

def observed : Submodule ℂ ((E →L[ℂ] E) × C(OnePoint ℕ, ℂ)) where
  carrier := {x | IsCompactOperator x.1 ∧ ∀ n : ℕ, p n x.1 = x.2 n}
  zero_mem' := ⟨isCompactOperator_zero,fun n => map_zero (p n)⟩
  add_mem' := by
    rintro x y ⟨hx,u⟩ ⟨hy,v⟩
    exact ⟨hx.add hy,fun n => (map_add (p n) x.1 y.1).trans (congrArg₂ (· + ·) (u n) (v n))⟩
  smul_mem' := by
    rintro c x ⟨hx,u⟩
    exact ⟨hx.smul c,fun n => (map_smul (p n) c x.1).trans (congrArg (c • ·) (u n))⟩

instance observed_complete [CompleteSpace E] : CompleteSpace (observed p) := by
  suffices h : IsClosed (observed p : Set ((E →L[ℂ] E) × C(OnePoint ℕ, ℂ))) from h.completeSpace_coe
  change IsClosed {x : (E →L[ℂ] E) × C(OnePoint ℕ, ℂ) |
    IsCompactOperator x.1 ∧ ∀ n : ℕ, p n x.1 = x.2 n}
  rw [Set.ofPred_and]
  refine IsClosed.inter ?_ ?_
  · have h : IsClosed {A : E →L[ℂ] E | IsCompactOperator A} := isClosed_setOfPred_isCompactOperator
    exact h.preimage continuous_fst
  rw [Set.ofPred_forall]
  exact isClosed_iInter fun n => isClosed_eq ((p n).continuous.comp continuous_fst)
    ((ContinuousMap.evalCLM ℂ (n : OnePoint ℕ)).continuous.comp continuous_snd)

def limitModel (r : ∀ (u : E) (l : E →L[ℂ] ℂ),
    Tendsto (fun n => p n (l.smulRight u)) atTop (𝓝 (l u))) : Model (observed p) E where
  op := (ContinuousLinearMap.fst ℂ _ _).comp (observed p).subtypeL
  tr := (ContinuousMap.evalCLM ℂ (∞ : OnePoint ℕ)).comp
    ((ContinuousLinearMap.snd ℂ _ _).comp (observed p).subtypeL)
  injective := by
    intro x y h
    change x.val.1 = y.val.1 at h
    refine Subtype.ext (Prod.ext h (ContinuousMap.ext ?_))
    have e (n : ℕ) : x.val.2 n = y.val.2 n := by
      rw [← x.property.2 n,h,y.property.2 n]
    exact congrFun (OnePoint.denseRange_coe.equalizer x.val.2.continuous y.val.2.continuous
      (funext e))
  compact := fun x => x.property.1
  rankOne := by
    intro u l
    let f : OnePoint ℕ → ℂ := OnePoint.rec (l u) (fun n => p n (l.smulRight u))
    have c : Continuous f := (continuous_iff_from_nat f).mpr (r u l)
    have k : IsCompactOperator (l.smulRight u) :=
      (isCompactOperator_of_locallyCompactSpace_dom l).clm_comp
        (ContinuousLinearMap.toSpanSingleton ℂ u)
    exact ⟨⟨⟨l.smulRight u,⟨f,c⟩⟩,k,fun _ => rfl⟩,fun _ => rfl,rfl⟩

end Toda.Trace
