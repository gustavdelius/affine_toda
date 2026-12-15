import SignedGas
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode Real
open Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R]

omit [Fintype J] in
theorem split_small (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*π)
    (j : J ⊕ J) : ‖(balancedGas g).charge j‖^2 < 4*π := by
  cases j with
  | inl j => exact hq j
  | inr j => simpa [balancedGas,signedCharge] using hq j

theorem signed_limit {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*π) :
    let b := fun k => square (ha k) (ht k) (hw k)
    let G := continuumGreen (P := P) L
    Tendsto (fun k => latticeXi (b k) (balancedGas g) Fin.elim0) atTop
      (𝓝 (Xi L (continuum (balancedGas g) Fin.elim0 G))) := by
  intro b G
  have hp : 0 < P := Fact.out
  obtain ⟨γ,hγ,hu,hs⟩ := small_exponent (balancedGas g) (split_small g hq)
    (fun i => Fin.elim0 i)
  exact (square_limit (balancedGas g) Fin.elim0 G ha ht hw hz hL
    (by linarith [min_le_left P L] : min P L / 4 ≤ 2*P+L)
    (by positivity : 0 ≤ L/P+4+1/(2*π)) hγ hu hs
    (fun i => Fin.elim0 i) (fun i => Fin.elim0 i)
    (fun k => log_bound (ha k) (ht k) (hw k)) (green_limit ha ht hw hz)).2.2.2.1

end Toda.OS
