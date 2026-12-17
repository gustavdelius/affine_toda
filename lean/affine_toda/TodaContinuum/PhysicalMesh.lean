module

public import Mathlib.MeasureTheory.Function.SimpleFuncDense
public import Mathlib.MeasureTheory.MeasurableSpace.Instances

/-! Quantizations with finitely many sites in a prescribed set.
Every point of that set is recovered in the limit. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Filter Topology MeasureTheory TopologicalSpace

variable {α : Type*} [PseudoMetricSpace α] [MeasurableSpace α] [OpensMeasurableSpace α]

theorem quantize {s : Set α} [SeparableSpace s] (hs : s.Nonempty) :
    ∃ (N : ℕ → ℕ) (x : ∀ n, Fin (N n) → α) (label : ∀ n, α → Fin (N n)),
      (∀ n i, x n i ∈ s) ∧ (∀ n, Measurable (label n)) ∧
      ∀ y ∈ s, Tendsto (fun n => x n (label n y)) atTop (𝓝 y) := by
  classical
  obtain ⟨z,hz⟩ := hs
  let f := SimpleFunc.approxOn id measurable_id s z hz
  let N := fun n => Fintype.card (f n).range
  let e : ∀ n, (f n).range ≃ Fin (N n) := fun n => Fintype.equivFin _
  let x : ∀ n, Fin (N n) → α := fun n i => ((e n).symm i).val
  let key : ∀ n, α → Fin (N n) := fun n y =>
    if h : y ∈ (f n).range then e n ⟨y,h⟩ else e n ⟨f n z,(f n).mem_range_self z⟩
  let label := fun n => (f n).map (key n)
  refine ⟨N,x,fun n => label n,?_,fun n => (label n).measurable,?_⟩
  · intro n i
    exact SimpleFunc.forall_mem_range.mpr
      (fun y => SimpleFunc.approxOn_mem measurable_id hz n y) _ ((e n).symm i).property
  · intro y hy
    have a : Tendsto (fun n => f n y) atTop (𝓝 y) :=
      SimpleFunc.tendsto_approxOn measurable_id hz (x := y) (subset_closure hy)
    apply a.congr'
    filter_upwards with n
    change f n y = ((e n).symm (key n (f n y))).val
    unfold key
    rw [dite_eq_left ((f n).mem_range_self y),Equiv.symm_apply_apply]

theorem quantize_all [Nonempty α] [SecondCountableTopology α] :
    ∃ (N : ℕ → ℕ) (x : ∀ n, Fin (N n) → α) (label : ∀ n, α → Fin (N n)),
      (∀ n, Measurable (label n)) ∧
      ∀ y, Tendsto (fun n => x n (label n y)) atTop (𝓝 y) := by
  obtain ⟨N,x,l,_,h,c⟩ := quantize (Set.univ_nonempty (α := α))
  exact ⟨N,x,l,h,fun y => c y (Set.mem_univ y)⟩

end Toda.Physical
