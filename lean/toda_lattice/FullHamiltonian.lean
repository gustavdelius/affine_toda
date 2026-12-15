import Interleave
import DensityLimit
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L)

/-- Full sequence, including the vacuum-energy limit, in the small-charge regime. -/
theorem full_hamiltonian (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) (hα : ∀ j, ‖α j‖^2 ≤ 2) (hu : β^2 < 2*Real.pi) :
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
  apply b.hamiltonian_of_orders α β z w hz hw hα hu
  apply b.all_positive
  intro j
  change ‖β • α j‖^2 < _
  rw [norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
  linarith [mul_le_mul_of_nonneg_left (hα j) (sq_nonneg β)]

/-- No dependence on the choice of refining square meshes at fixed length. -/
theorem same_evolution (c : Schedule L) (g : GasData J R 0)
    (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    {U V : ℝ → H R →L[ℂ] H R} (hb : GridLimit ((b.rows R).step g) b.t U)
    (hc : GridLimit ((c.rows R).step g) c.t V) {t : ℝ} (ht : 0 ≤ t) : U t = V t :=
  b.grid_unique c g hq ((b.interleave c).all_densities g) hb hc ht

end Toda.Cylinder.Sine.Schedule
