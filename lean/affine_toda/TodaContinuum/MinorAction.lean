module

public import TodaContinuum.MinorTuple
public import Mathlib.MeasureTheory.Integral.Prod
public import Mathlib.MeasureTheory.Function.L2Space

/-! Action of a bounded continuous kernel on an integrable function. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
  {μ : Measure α} [IsFiniteMeasure μ] {f : α → ℂ}

structure Good (K : α → α → ℂ) : Prop where
  cont : Continuous (Function.uncurry K)
  bound : ∃ D : ℝ, 0 ≤ D ∧ ∀ i j, ‖K i j‖ ≤ D

def action (μ : Measure α) (K : α → α → ℂ) (f : α → ℂ) (x : α) :=
  ∫ y, K x y * f y ∂μ

omit [IsFiniteMeasure μ] [SecondCountableTopology α] in
theorem row (h : Good K) (i : Integrable f μ) (x : α) :
    Integrable (fun y => K x y * f y) μ := by
  obtain ⟨_,_,d⟩ := h.bound
  have a : Continuous (K x) := h.cont.comp (continuous_const.prodMk continuous_id)
  exact i.bdd_mul a.aestronglyMeasurable (Eventually.of_forall (d x))

theorem acts (h : Good K) (i : Integrable f μ) :
    Integrable (action μ K f) μ := by
  obtain ⟨_,_,d⟩ := h.bound
  have a : Integrable (fun p : α × α => K p.1 p.2 * f p.2) (μ.prod μ) :=
    (i.comp_snd μ).bdd_mul h.cont.aestronglyMeasurable
      (Eventually.of_forall fun p => d p.1 p.2)
  exact a.integral_prod_left

theorem fubini {J : α → α → ℂ} (k : Good K) (j : Good J) (i : Integrable f μ) (x : α) :
    action μ K (action μ J f) x =
      ∫ z, (∫ y, K x y * J y z ∂μ) * f z ∂μ := by
  obtain ⟨D,hD,b⟩ := k.bound
  obtain ⟨B,_,d⟩ := j.bound
  have c : Continuous (fun p : α × α => K x p.1 * J p.1 p.2) :=
    (k.cont.comp (continuous_const.prodMk continuous_fst)).mul j.cont
  have l : Integrable (fun p : α × α => (K x p.1 * J p.1 p.2) * f p.2) (μ.prod μ) :=
    (i.comp_snd μ).bdd_mul (c := D*B) c.aestronglyMeasurable
      (Eventually.of_forall fun p => by
        rw [norm_mul]
        exact mul_le_mul (b _ _) (d _ _) (norm_nonneg _) hD)
  unfold action
  simp_rw [← integral_const_mul,← mul_assoc]
  rw [integral_integral_swap (f := fun y z => K x y * J y z * f z) l]
  simp_rw [integral_mul_const]

end Toda.Minor
