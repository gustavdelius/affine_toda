module

public import TodaDet.SplitLimit
public import TodaContinuum.PhysicalMesh
public import Mathlib.Topology.Metrizable.Uniformity

/-! Whole-line Volterra splitting for a bounded kernel on a finite measure.
No smallness condition, trace norm hypothesis or invertibility is required. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

theorem split_det {α C : Type*} [MeasurableSpace α] [TopologicalSpace α]
    [BorelSpace α] [SecondCountableTopology α] [TopologicalSpace.MetrizableSpace α]
    [Nonempty α] [Fintype C] [DecidableEq C] {μ : Measure α} [IsFiniteMeasure μ]
    {K L : α → α → ℂ} {Y : α → C → ℂ} {Q : C → α → ℂ}
    (r : α → ℝ) (kl : Minor.Good L)
    (cy : ∀ c, Continuous (fun t => Y t c)) (cq : ∀ c, Continuous (Q c))
    {B : ℝ} (p : 0 ≤ B) (by₀ : ∀ t c, ‖Y t c‖ ≤ B) (bq : ∀ c t, ‖Q c t‖ ≤ B)
    (strict : ∀ x y, r x ≤ r y → L x y = 0)
    (e : ∀ x y, K x y = L x y + ∑ c, (Y x c + ∫ t, L x t * Y t c ∂μ) * Q c y) :
    Fredholm.det μ K = (1 + Matrix.of (fun b c => ∫ t, Q b t * Y t c ∂μ)).det := by
  let _ : MetricSpace α := TopologicalSpace.metrizableSpaceMetric α
  obtain ⟨N,x,l,hl,hx⟩ := Physical.quantize_all (α := α)
  have t := kernel_limit hl hx kl cy cq p by₀ bq e
  have g := channel_limit (μ := μ) hl hx cy cq p by₀ bq
  apply tendsto_nhds_unique t
  exact g.congr' (Eventually.of_forall fun n => (finite_split r strict Y Q _ _).symm)

end Toda.SplitDet
