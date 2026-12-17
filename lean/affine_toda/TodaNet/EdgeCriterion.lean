module

public import TodaProof.WeakRoots

/-! Recover the dimension of the weak root space itself and the
point-spectrum criterion from a finite spanning theorem. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Toda.WeakDomain Submodule

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}

def space (V : ℝ → ι → ι → ℂ) (z : ℂ) : Submodule ℂ (State ι) :=
  span ℂ (rootSpace V z)

theorem criterion {A : Type*} [Finite A] {v : A → State ι} {N : ℕ}
    (rep : rootSpace V z = (span ℂ (Set.range v) : Set _))
    (dim : Module.finrank ℂ (span ℂ (Set.range v)) = N)
    (simple : rootSpace V z = {u | Graph V z u 0}) :
    (space V z : Set _) = rootSpace V z ∧ FiniteDimensional ℂ (space V z) ∧
    Module.finrank ℂ (space V z) = N ∧
    ((∃ u : State ι, u ≠ 0 ∧ Graph V z u 0) ↔ N ≠ 0) := by
  have eq : space V z = span ℂ (Set.range v) := by rw [space,rep,span_eq]
  have mem : (space V z : Set _) = rootSpace V z := by rw [eq,← rep]
  have fin : FiniteDimensional ℂ (space V z) := by
    rw [eq]
    exact FiniteDimensional.span_of_finite ℂ (Set.finite_range _)
  have count : Module.finrank ℂ (space V z) = N := by rw [eq,dim]
  refine ⟨mem,fin,count,?_⟩
  have g (x : State ι) : x ∈ space V z ↔ Graph V z x 0 :=
    Set.ext_iff.mp (mem.trans simple) x
  have test : N ≠ 0 ↔ space V z ≠ ⊥ := by
    rw [← count]
    exact not_congr Submodule.finrank_eq_zero
  rw [test,(space V z).ne_bot_iff]
  exact exists_congr fun x => by rw [g,and_comm]

end Toda.SimpleNet
