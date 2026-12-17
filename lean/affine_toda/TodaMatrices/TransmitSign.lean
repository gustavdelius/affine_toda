module

public import TodaMatrices.TransmitPhase
public import Mathlib.Tactic.LinearCombination

/-! Odd cycle obstruction to restoring the physical shift with a diagonal conjugation. -/
@[expose] public section
noncomputable section
namespace Toda.Transmit
open Matrix Complex
open scoped Real

variable {q X : ℂ} {a : Phase}

private theorem wrong_entry (hq : q ≠ 0) (ha : ∀ i, a i ≠ 0) (D : Phase) (i : Site) :
    (block anti (q*X) a q * diagonal D * crossed vector X a q) (i+1) i =
      q * X * a (i+1) * (D i + D (i+1)) := by
  have h₀ := ha 0
  have h₁ := ha 1
  have h₂ := ha 2
  have all : ∀ k : Fin 3, k = 0 ∨ k = 1 ∨ k = 2 := by decide
  rw [Matrix.mul_apply]
  rcases all i with rfl | rfl | rfl <;>
    simp [Matrix.mul_diagonal, Fin.sum_univ_three, block, crossed, vector, anti, incoming]
  all_goals field_simp
  ring

/-- Use q here for the sign-reversed parameter. The physical shift is then +qX.
Even an arbitrary nonsingular diagonal conjugation and an arbitrary scalar fail. -/
theorem wrong_sign (hq : q ≠ 0) (hX : X ≠ 0) (ha : ∀ i, a i ≠ 0)
    (D : Phase) (hd : D 0 ≠ 0) (c : ℂ) :
    block anti (q*X) a q * diagonal D * crossed vector X a q ≠ c • diagonal D := by
  intro e
  have step (i : Site) : D i + D (i+1) = 0 := by
    have ne : i+1 ≠ i := by
      have all : ∀ k : Fin 3, k+1 ≠ k := by decide
      exact all i
    have h := wrong_entry (X := X) hq ha D i
    rw [e, Matrix.smul_apply, Matrix.diagonal_apply_ne _ ne, smul_zero] at h
    exact (mul_eq_zero.mp h.symm).resolve_left (mul_ne_zero (mul_ne_zero hq hX) (ha _))
  apply hd
  have e₁ : D 0 + D 1 = 0 := step 0
  have e₂ : D 1 + D 2 = 0 := step 1
  have e₃ : D 2 + D 0 = 0 := step 2
  linear_combination (e₁ - e₂ + e₃) / 2

theorem physical_wrong_sign (ω : ℝ) (θ θd : ℂ) {a : Phase} (ha : ∀ i, a i ≠ 0)
    (D : Phase) (hd : D 0 ≠ 0) (c : ℂ) :
    let r := exp (-I*π*ω)
    block anti (spectral ω (θ-I*π) θd) a r * diagonal D * crossed vector (spectral ω θ θd) a r
      ≠ c • diagonal D := by
  dsimp only
  rw [spectral_shift ω θ θd rfl, neg_neg]
  exact wrong_sign (exp_ne_zero _) (exp_ne_zero _) ha D hd c

end Toda.Transmit
