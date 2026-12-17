module

public import TodaSchatten.Forward
public import TodaSchatten.Reverse
public import TodaSchatten.Transport

/-! The finite-rank dual criterion and Schatten class one agree.
This also holds after transfer from an equivalent Banach norm. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

open TauCeti.OperatorIdealFamily
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →L[ℂ] E}

theorem nuclear_iff : Heat.TraceClass A ↔ A.nuclearENorm ≠ ∞ :=
  ⟨fun h => forward h (compact h),reverse⟩

theorem singular_iff : Heat.TraceClass A ↔ Summable A.singularValue :=
  nuclear_iff.trans A.nuclearENorm_ne_top_iff_summable

theorem traceClass_iff : Heat.TraceClass A ↔
    A ∈ ((traceClass ℂ).operatorGauge E E).finiteSubmodule :=
  singular_iff.trans (mem_finiteSubmodule_traceClass_iff A).symm

theorem schatten_iff : Heat.TraceClass A ↔
    A ∈ ((schatten ℂ 1 le_rfl).operatorGauge E E).finiteSubmodule := by
  rw [schatten_one]
  exact traceClass_iff

variable {X : Type} [NormedAddCommGroup X] [NormedSpace ℂ X]
  (e : X ≃L[ℂ] E) {B : X →L[ℂ] X}

theorem model_iff : Heat.TraceClass B ↔ Summable (e.conjContinuousAlgEquiv B).singularValue :=
  (transport_iff e).symm.trans singular_iff

theorem model_compact (h : Heat.TraceClass B) :
    IsCompactOperator (e.conjContinuousAlgEquiv B) := compact (transport e h)

end Toda.Schatten
