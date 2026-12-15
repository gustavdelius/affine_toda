module

public import TodaContinuum.Matrix
public import TodaContinuum.PhysicalRate
public import Mathlib.Topology.Metrizable.Uniformity
public import TodaContinuum.PhysicalMesh

/-! Locally uniform convergence on the physical sheet for an actual
cyclic soliton on the whole line. The exponential weight absorbs the tails. -/
@[expose] public section
noncomputable section
namespace Toda.CyclicLimit
open Filter Topology MeasureTheory Matrix Toda.Modal
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

def sheet (h : ℕ) (m : ℝ) : Set ℂ :=
  ⋂ b : Particle h, {z : ℂ | (particleMass m b.val:ℂ)^2 - z ∈ Complex.slitPlane}

theorem sheet_open (h : ℕ) [NeZero h] (m : ℝ) : IsOpen (sheet h m) :=
  isOpen_iInter_of_finite fun _b =>
    Complex.isOpen_slitPlane.preimage (continuous_const.sub continuous_id)

def rates (h : ℕ) (m : ℝ) (z : ℂ) (b : Particle h) := Regular.rate m b.val z

def measure (m : ℝ) (a : ZMod h) :=
  (Physical.μ (particleMass m a)).prod (Measure.count : Measure (Fin h))

def kernel (m : ℝ) (a : ZMod h) (ξ : ℂ) :=
  Minor.kernel (rates h m) (first m a ξ) (second h)

def determinant (m : ℝ) (a : ZMod h) (ξ z : ℂ) :=
  Fredholm.det (measure m a) (kernel m a ξ z)

def mesh (m : ℝ) (a : ZMod h) (ξ : ℂ) {n : ℕ}
    (s : Fin n → ℝ × Fin h) (l : ℝ × Fin h → Fin n) :=
  Pais.nystrom (first m a ξ) (second h) (fun i => (s i).1) (fun i => (s i).2)
    (fun i => (Fredholm.cell (measure m a) l i : ℂ))

theorem finite (hm : 0 < m) (ha : a ≠ 0) : IsFiniteMeasure (measure m a) := by
  have := Physical.finite (particle_positive ha hm)
  unfold measure
  infer_instance

theorem convergence {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → ℝ × Fin h}
    {l : ∀ n, ℝ × Fin h → Fin (N n)}
    (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hl : ∀ n, Measurable (l n))
    (hx : ∀ᵐ y ∂measure m a, Tendsto (fun n => x n (l n y)) atTop (𝓝 y)) :
    AnalyticOnNhd ℂ (determinant m a ξ) (sheet h m) ∧
    TendstoLocallyUniformlyOn
      (fun n z => Pais.sampled (rates h m z) (mesh m a ξ (x n) (l n)))
      (determinant m a ξ) atTop (sheet h m) := by
  have := finite hm ha
  obtain ⟨B,b,p,q⟩ := bounded hm ha reg
  have hs (z) (hz : z ∈ sheet h m) (i : Particle h) :
      (particleMass m i.val:ℂ)^2 - z ∈ Complex.slitPlane := Set.mem_iInter.mp hz i
  refine Minor.birman (κ := rates h m) (V₁ := first m a ξ) (V₂ := second h)
    hl hx (sheet_open h m) (fun i z hz => (Physical.rate_diff (hs z hz i)).differentiableWithinAt)
    (fun z hz i => Physical.rate_pos (hs z hz i)) ?_ (first_cont hm ha reg) b
    (fun n i c => p _ _ c) (fun n i c => q _ c _)
  intro c
  apply continuous_prod_of_discrete_right.mpr
  intro i
  exact continuous_const (y := second h 0 i c)

theorem exists_mesh (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    AnalyticOnNhd ℂ (determinant m a ξ) (sheet h m) ∧
    ∃ g : ℕ → Pais.Grid (Particle h), TendstoLocallyUniformlyOn
      (fun n z => Pais.sampled (rates h m z) (g n)) (determinant m a ξ) atTop (sheet h m) := by
  let _ : MetricSpace (Fin h) := TopologicalSpace.metrizableSpaceMetric (Fin h)
  obtain ⟨N,x,l,hl,hx⟩ := Physical.quantize_all (α := ℝ × Fin h)
  obtain ⟨r,t⟩ := convergence hm ha reg hl (Eventually.of_forall hx)
  exact ⟨r,fun n => mesh m a ξ (x n) (l n),t⟩

end Toda.CyclicLimit
