import FreeSmoothing
import CommonSign
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

/-- On the occupation-space refinement, the remaining input is weak
convergence at positive times. -/
theorem reconstruct {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
    (b : Schedule L) (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) (hα : ∀ j, ‖α j‖^2 ≤ 2) (hu : β^2 < 2*Real.pi)
    {U : ℝ → H R →L[ℂ] H R}
    (h0 : U 0 = 1) (hm : (b.rows R).elements (background α β z w hz hw) U) :
    let g := background α β z w hz hw
    Evolution U ∧ Reflects U (S R) ∧ (hamiltonian U).domain.topologicalClosure = ⊤ ∧
    (hamiltonian U).IsClosed ∧
    (∀ x y, (x,y) ∈ (hamiltonian U).graph ↔ dualPair U (S R) x y) ∧
    ∃ (E₀ : ℝ) (v : H R), ‖v‖ = 1 ∧
      Tendsto (fun i => -((b.t i:ℝ)+1) * Real.log (scaledRadius ((b.rows R).m i) g)) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H R), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  exact (b.rows R).toda_reconstruction α β z w hz hw hα hu symmetric (involution R)
    (fun _ => compatible) (b.free_zero R) (b.free_compact R) h0 hm

end Toda.Cylinder.Sine.Schedule
