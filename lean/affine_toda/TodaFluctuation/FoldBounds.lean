module

public import TodaFluctuation.FoldMode

/-! Integrability and boundedness in the physical cyclic coordinates. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Toda.Classical (wave)
open MeasureTheory

variable {μ : ℝ}

private theorem differences {ι : Type*} (w c : ι → ℂ) (p : ι → ι) (d : ℂ)
    (reg : ∀ i x, tau (c i) d μ x ≠ 0) :
    (∀ j, Continuous (fun x =>
      w j * tangent (c j) d μ x - w (p j) * tangent (c (p j)) d μ x)) ∧
    (0 < μ → d ≠ 0 → Domain.L2 (fun j x =>
      w j * head (c j) d μ x - w (p j) * head (c (p j)) d μ x)) := by
  constructor
  · intro j
    exact ((tangent_cont (reg j)).const_mul (w j)).sub
      ((tangent_cont (reg (p j))).const_mul (w (p j)))
  intro hm hd j
  exact ((head_L2 hm hd (reg j)).const_mul (w j)).sub
    ((head_L2 hm hd (reg (p j))).const_mul (w (p j)))

variable {n a : ℕ} [NeZero (2*n)] {ξ : ℂ}

theorem modeHead_L2 (hm : 0 < μ) (hd : D n a ξ ≠ 0) (reg : Regular n a ξ μ) :
    Domain.L2 (modeHead (n := n) a ξ μ) := by
  unfold modeHead
  exact (differences (ι := ZMod (2*n)) (wave n) (C a ξ) (· - 1) (D n a ξ) reg).2 hm hd

theorem modeTangent_cont (reg : Regular n a ξ μ) (j : ZMod (2*n)) :
    Continuous (modeTangent a ξ μ j) := by
  unfold modeTangent
  exact (differences (ι := ZMod (2*n)) (wave n) (C a ξ) (· - 1) (D n a ξ) reg).1 j

theorem modeTangent_bounded (hm : 0 < μ) (hd : D n a ξ ≠ 0) (reg : Regular n a ξ μ)
    (j : ZMod (2*n)) : ∃ M : ℝ, ∀ x, ‖modeTangent a ξ μ j x‖ ≤ M :=
  Domain.bounded (modeTangent_cont reg j)
    (modeTangent_left hm a ξ j) (modeTangent_right hm hd j)

end Toda.Folded
