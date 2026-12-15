import OrderZero
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L)

/-- Convergence of the strictly positive finite orders suffices for the
whole sequence. Neither operator convergence nor a tail estimate is an input. -/
theorem hamiltonian_of_orders (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) (hα : ∀ j, ‖α j‖^2 ≤ 2) (hu : β^2 < 2*Real.pi)
    (ho : b.PositiveOrders (background α β z w hz hw)) :
    let g := background α β z w hz hw
    ∃ U : ℝ → H R →L[ℂ] H R,
    PositiveTimes ((b.rows R).step g) b.t U ∧
    GridLimit ((b.rows R).step g) b.t U ∧
    (∀ t, 0 < t → IsCompactOperator (U t)) ∧
    Evolution U ∧ Reflects U (S R) ∧ (hamiltonian U).domain.topologicalClosure = ⊤ ∧
    (hamiltonian U).IsClosed ∧
    (∀ x y, (x,y) ∈ (hamiltonian U).graph ↔ dualPair U (S R) x y) ∧
    ∃ (E₀ : ℝ) (v : H R), ‖v‖ = 1 ∧
      Tendsto (fun i => -((b.t i:ℝ)+1) * Real.log (scaledRadius ((b.rows R).m i) g))
        atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H R), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  intro g
  have hq (j) : ‖g.charge j‖^2 < 4*Real.pi := by
    change ‖β • α j‖^2 < _
    rw [norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
    linarith [mul_le_mul_of_nonneg_left (hα j) (sq_nonneg β)]
  obtain ⟨U,h⟩ := b.grid_of_orders g hq (b.all_orders g ho)
  have hm := b.elements_of_grid g h
  have hp := (b.rows R).positive_times g hq symmetric (involution R)
    (fun _ => compatible) (b.free_compact R) hm
  exact ⟨U,hp,h,fun _ ht => b.compact_limit g hp ht,
    b.reconstruct α β z w hz hw hα hu h.evolution.zero hm⟩

end Toda.Cylinder.Sine.Schedule
