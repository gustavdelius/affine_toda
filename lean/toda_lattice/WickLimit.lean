import WickBlocks
import NormVacuum
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H}

def wickLimit (w : ℕ → ℕ → Window P L R H) (g : GasData J R 0)
    (ht : ∀ n i, (((w n i).k:ℝ)+1) * (w n i).m.a = dt n)
    (hl : ∀ n, Tendsto (fun i => ((w n i).cutoff g).op) atTop (𝓝 (U (dt n)))) :
    NormLimit R J U where
  b := fun n i => (w n i).cutoff g
  duration := ht
  limit := hl
  lower := ⟨1,zero_lt_one,Eventually.of_forall fun i => (w 0 i).lower g⟩

theorem wick_vacuum [CompleteSpace H] [Nontrivial H]
    (w : ℕ → ℕ → Window P L R H) (g : GasData J R 0)
    (ht : ∀ n i, (((w n i).k:ℝ)+1) * (w n i).m.a = dt n)
    (hl : ∀ n, Tendsto (fun i => ((w n i).cutoff g).op) atTop (𝓝 (U (dt n))))
    (h : Evolution U) :
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => ((w 0 i).cutoff g).energy 1) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re :=
  NormLimit.hamiltonian_vacuum h (wickLimit w g ht hl)

end Toda.OS
