module

public import TodaSchatten.Basis
public import TodaSchatten.Limit

/-! The ordinary Hilbert trace. Diagonal sums are unconditional in
every Hilbert basis and agree with the partial traces in any equivalent norm. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →L[ℂ] E}

variable {l : ℂ}

structure HasTrace (A : E →L[ℂ] E) (l : ℂ) : Prop where
  singular : Summable A.singularValue
  basis : ∀ {ι : Type} (b : HilbertBasis ι ℂ E),
    HasSum (fun i => ⟪b i,A (b i)⟫_ℂ) l

def trace (A : E →L[ℂ] E) : ℂ :=
  let b := (exists_hilbertBasis ℂ E).choose_spec.choose
  ∑' i, ⟪b i,A (b i)⟫_ℂ

theorem HasTrace.value (h : HasTrace A l) : trace A = l :=
  (h.basis (exists_hilbertBasis ℂ E).choose_spec.choose).tsum_eq

omit [CompleteSpace E] in
theorem HasTrace.absolute (h : HasTrace A l) {ι : Type} (b : HilbertBasis ι ℂ E) :
    Summable fun i => ‖⟪b i,A (b i)⟫_ℂ‖ := (h.basis b).summable.norm

theorem HasTrace.compact (h : HasTrace A l) : IsCompactOperator A :=
  ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top
    (A.nuclearENorm_ne_top_iff_summable.mpr h.singular)

theorem HasTrace.schatten (h : HasTrace A l) :
    A ∈ ((TauCeti.OperatorIdealFamily.schatten ℂ 1 le_rfl).operatorGauge E E).finiteSubmodule :=
  schatten_iff.mp (singular_iff.mpr h.singular)

variable [SecondCountableTopology E]
variable {X : Type} [NormedAddCommGroup X] [NormedSpace ℂ X] (e : X ≃L[ℂ] E)
  {B : X →L[ℂ] X}

theorem trace_iff : HasTrace (e.conjContinuousAlgEquiv B) l ↔
    Heat.TraceClass B ∧ ∀ P : Heat.PartialTrace X, Tendsto (fun n => P.tr n B) atTop (𝓝 l) := by
  constructor
  · intro h
    have a := (model_iff e).mpr h.singular
    obtain ⟨c,p⟩ := common_limit e a
    obtain ⟨_,b,_⟩ := exists_hilbertBasis ℂ E
    have r := (basis_trace e b p).unique (h.basis b)
    exact ⟨a,r ▸ p⟩
  · exact fun h => ⟨(model_iff e).mp h.1,fun b => basis_trace e b h.2⟩

theorem trace_of_summable (s : Summable A.singularValue) : HasTrace A (trace A) := by
  obtain ⟨c,p⟩ := hilbert_limit (singular_iff.mpr s)
  have h : HasTrace A c :=
    (trace_iff (ContinuousLinearEquiv.refl ℂ E) (B := A)).mpr ⟨singular_iff.mpr s,p⟩
  rw [h.value]
  exact h

end Toda.Schatten
