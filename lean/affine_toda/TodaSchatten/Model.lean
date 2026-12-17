module

public import TodaSchatten.Evolution
public import TodaSchatten.Trace
public import TodaGeneration.Result

/-! Transfer the entire physical trace assertion to the Hilbert norm. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

open Toda.Heat (Op Resolves vacuum)
open Toda.Generation (solitonHeat vacuumHeat)
variable {h : ℕ} [NeZero h] {m s t : ℝ} {a : ZMod h} {ξ : ℂ}

theorem physical_class {A : Op h} :
    Heat.TraceClass A ↔ Summable (liftOp A).singularValue := model_iff (physical h)

theorem physical_trace {A : Op h} {l : ℂ} :
    Heat.HasTrace A l ↔ HasTrace (liftOp A) l := by
  have : Fact ((2 : ENNReal) ≠ ⊤) := ⟨by norm_num⟩
  exact (trace_iff (physical h)).symm

theorem relative_trace {A B : Op h} {l : ℂ} (p : Heat.HasTrace (A-B) l) :
    HasTrace (liftOp A - liftOp B) l := by
  rw [← lift_sub]
  exact physical_trace.mp p

end Toda.Schatten
