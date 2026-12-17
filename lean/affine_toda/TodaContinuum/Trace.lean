module

public import TodaContinuum.Limit

/-! The finite Jacobi traces converge on the cyclic sheet away from the
zero set. This is a scalar limit of finite matrices. -/
@[expose] public section
noncomputable section
namespace Toda.CyclicLimit
open Filter Topology MeasureTheory Matrix Toda.Modal
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

theorem trace_limit {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → ℝ × Fin h}
    {l : ∀ n, ℝ × Fin h → Fin (N n)}
    (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hl : ∀ n, Measurable (l n))
    (hx : ∀ᵐ y ∂measure m a, Tendsto (fun n => x n (l n y)) atTop (𝓝 y))
    {z : ℂ} (hz : z ∈ sheet h m) (nz : determinant m a ξ z ≠ 0) :
    Tendsto (fun n =>
      let A := Minor.family (kernel m a ξ) (x n) (Fredholm.cell (measure m a) (l n))
      ((A z)⁻¹ * deriv A z).trace) atTop (𝓝 (logDeriv (determinant m a ξ) z)) := by
  have := finite hm ha
  obtain ⟨B,b,p,q⟩ := bounded hm ha reg
  have hd : ∀ i, DifferentiableOn ℂ (fun w => rates h m w i) (sheet h m) :=
    fun i w hw => (Physical.rate_diff (Set.mem_iInter.mp hw i)).differentiableWithinAt
  have hk : ∀ w ∈ sheet h m, ∀ i, 0 < (rates h m w i).re :=
    fun w hw i => Physical.rate_pos (Set.mem_iInter.mp hw i)
  have u (c : Particle h) : Continuous (fun t : ℝ × Fin h => second h t.1 t.2 c) := by
    apply continuous_prod_of_discrete_right.mpr
    intro i
    exact continuous_const (y := second h 0 i c)
  exact Minor.trace_limit (K := kernel m a ξ) hl hx
    (Minor.kernel_cont hd hk u (first_cont hm ha reg))
    (Minor.kernel_bound (x := x) (V₁ := first m a ξ) (V₂ := second h) hd hk b
      (fun n i c => p _ _ c) (fun n i c => q _ c _))
    (sheet_open h m) (Minor.kernel_diff hd hk) hz nz

end Toda.CyclicLimit
