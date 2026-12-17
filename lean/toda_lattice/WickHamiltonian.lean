import WeakVacuum
open Filter Topology Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Refinement
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

/-- Small-coupling reconstruction criterion. The remaining analytic inputs
are the two free estimates and weak convergence of the interacting blocks. -/
theorem toda_reconstruction {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
    {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H] [Nontrivial H]
    (b : Refinement L R H) (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) (hα : ∀ j, ‖α j‖^2 ≤ 2) (hu : β^2 < 2*Real.pi)
    {U : ℝ → H →L[ℂ] H} {S : H →L[ℂ] H}
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (hi : Function.Involutive S)
    (hp : ∀ i, (b.cut (background α β z w hz hw) i).compatible S)
    (hzero : FreeZero b.base b.T) (hf : b.freeCompact)
    (h0 : U 0 = 1) (hm : b.elements (background α β z w hz hw) U) :
    let g := background α β z w hz hw
    Evolution U ∧ Reflects U S ∧ (hamiltonian U).domain.topologicalClosure = ⊤ ∧
    (hamiltonian U).IsClosed ∧
    (∀ x y, (x,y) ∈ (hamiltonian U).graph ↔ dualPair U S x y) ∧
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => -((b.T i:ℝ)+1) * Real.log (scaledRadius (b.m i) g)) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  intro g
  have hq (j) : ‖g.charge j‖^2 < 4*Real.pi := by
    change ‖β • α j‖^2 < _
    rw [norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
    linarith [mul_le_mul_of_nonneg_left (hα j) (sq_nonneg β)]
  obtain ⟨he,hr,hv⟩ := b.weak_vacuum g hq hs hi hp hzero hf h0 hm
  exact ⟨he,hr,dense_domain he hr hi,closed_generator he hr hi,krein_graph he hr hi,hv⟩

end Toda.OS.Refinement
