module

public import TodaContinuum.Series
public import Mathlib.MeasureTheory.Integral.Prod
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-! A density change on the base space induces the product density
on the k-fold measure used in each Fredholm coefficient. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

open scoped ENNReal
variable {α : Type*} [MeasurableSpace α]

theorem tuple_density {n : ℕ} (v : Fin n → Measure α) [∀ i, SigmaFinite (v i)]
    {f : α → ℝ≥0∞} (m : Measurable f) :
    (∫⁻ x : Fin n → α, ∏ i, f (x i) ∂Measure.pi v) = ∏ i, ∫⁻ y, f y ∂v i := by
  induction n with
  | zero => simp
  | succ n ih =>
    have t : Measurable (fun x : Fin n → α => ∏ i, f (x i)) :=
      Finset.measurable_prod _ fun i _ => m.comp (measurable_pi_apply i)
    calc
      _ = ∫⁻ x : α × (Fin n → α), f x.1 * ∏ i, f (x.2 i)
          ∂(v 0).prod (Measure.pi fun i : Fin n => v i.succ) := by
        rw [MeasurePreserving.lintegral_map_equiv _ _
          (measurePreserving_piFinSuccAbove v 0).symm]
        simp only [MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv,
          Fin.prod_univ_succ, Fin.insertNth_zero, Equiv.coe_fn_mk, Fin.cons_succ,
          Fin.zero_succAbove, cast_eq, Fin.cons_zero]
      _ = _ := by
        rw [lintegral_prod_mul m.aemeasurable t.aemeasurable,
          ih (fun i => v i.succ),Fin.prod_univ_succ]

variable {μ ν : Measure α} [IsFiniteMeasure μ] [IsFiniteMeasure ν]

theorem product_density {f : α → ℝ≥0∞} (e : μ = ν.withDensity f)
    (m : Measurable f) (k : ℕ) :
    product μ k = (product ν k).withDensity (fun x => ∏ i, f (x i)) := by
  refine Measure.pi_eq fun s hs => ?_
  rw [withDensity_apply _ (MeasurableSet.univ_pi hs),product,Measure.restrict_pi_pi,tuple_density _ m]
  exact Finset.prod_congr rfl fun i _ => by rw [e,withDensity_apply _ (hs i)]

end Toda.SplitDet
