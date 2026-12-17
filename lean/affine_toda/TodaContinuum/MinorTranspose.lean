module

public import TodaContinuum.MinorEquation

/-! Transposition supplies the second resolvent identity, even for
nonsymmetric kernels. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

variable [MeasurableSpace α] (μ : Measure α)

theorem transpose_det (K : α → α → ℂ) :
    det μ (fun a t => K t a) = det μ K := by
  have m (k : ℕ) (s : Fin k → α) :
      integrand (fun a t => K t a) s = integrand K s :=
    Matrix.det_transpose (sample K s)
  unfold det term
  simp_rw [m]

theorem transpose_resolvent (K : α → α → ℂ) (a t : α) :
    resolvent μ (fun a t => K t a) a t = resolvent μ K t a := by
  have e : border (fun a t => K t a) a t = fun i j => border K t a j i := by
    funext i j
    unfold border
    ring
  rw [resolvent,e,transpose_det μ (border K t a),transpose_det μ K]
  rfl

variable [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
    {μ : Measure α} [IsFiniteMeasure μ]
    {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

theorem right_equation (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : Continuous (Function.uncurry K)) (hd : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D)
    (nz : det μ K ≠ 0) (a t : α) :
    resolvent μ K a t + ∫ y, resolvent μ K a y * K y t ∂μ = K a t := by
  have l := equation (K := fun i j => K j i) hl hx (c.comp continuous_swap) hd
    (fun i j => b j i) (by rwa [transpose_det]) t a
  simpa only [transpose_resolvent,mul_comm] using l

end Toda.Minor
