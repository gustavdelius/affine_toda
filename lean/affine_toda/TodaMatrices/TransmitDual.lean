module

public import TodaMatrices.Transmit
public import Mathlib.Tactic.LinearCombination

/-! Positive generators suffice to detect nonisomorphism at the wrong physical shift. -/
@[expose] public section
noncomputable section
namespace Toda.Transmit
open Matrix

def barE (z : ℂ) (i : Site) : Matrix Site Site ℂ :=
  Matrix.of fun a b => if a = i+1 then (if b = i then z else 0) else 0

def vecE (y : ℂ) (i : Site) : Matrix Site Site ℂ := (barE y i)ᵀ

def ki (q : ℂ) (i : Site) : Matrix Site Site ℂ :=
  diagonal fun a => if a = i then q⁻¹ else if a = i+1 then q else 1

/-- Part VI uses S(eᵢ) = −kᵢ⁻¹ eᵢ. -/
def dualE (q y : ℂ) (i : Site) := (-(ki q i * vecE y i))ᵀ

theorem dual_generator (q y : ℂ) (i : Site) : dualE q y i = barE (-y/q) i := by
  apply Matrix.ext
  intro a b
  by_cases h : a = i+1 <;> by_cases g : b = i <;>
    simp [dualE, ki, vecE, barE, h, g, div_eq_mul_inv, mul_comm]

theorem no_reversed_intertwiner {z : ℂ} (hz : z ≠ 0) (C : Matrix Site Site ℂ)
    (h : ∀ i, C * barE (-z) i = barE z i * C) : C = 0 := by
  have d (i : Site) : C (i+1) (i+1) + C i i = 0 := by
    have e := congrArg (fun M : Matrix Site Site ℂ => M (i+1) i) (h i)
    simp [Matrix.mul_apply, barE, ite_mul, mul_ite] at e
    refine (mul_eq_zero.mp (show (C (i+1) (i+1) + C i i)*z = 0 from ?_)).resolve_right hz
    linear_combination -e
  have d₀ : C 1 1 + C 0 0 = 0 := d 0
  have d₁ : C 2 2 + C 1 1 = 0 := d 1
  have d₂ : C 0 0 + C 2 2 = 0 := d 2
  have zero (i : Site) : C i i = 0 := by
    have sites : ∀ j : Fin 3, j = 0 ∨ j = 1 ∨ j = 2 := by decide
    rcases sites i with rfl | rfl | rfl
    · linear_combination (d₀ - d₁ + d₂) / 2
    · linear_combination (d₀ + d₁ - d₂) / 2
    · linear_combination (-d₀ + d₁ + d₂) / 2
  apply Matrix.ext
  intro i j
  obtain ⟨k,rfl⟩ : ∃ k : Site, j = k+1 := ⟨j-1, (sub_add_cancel j 1).symm⟩
  by_cases e : i = k+1
  · rw [e, zero, Matrix.zero_apply]
  · have f := congrArg (fun M : Matrix Site Site ℂ => M i k) (h k)
    simp [Matrix.mul_apply, barE, mul_ite, e, hz] at f
    exact f

/-- With q physical, an intertwiner from the dual at −q into the anti-vector at
the unchanged physical point −y/q must vanish. No assumption on its sparsity. -/
theorem wrong_dual {q y : ℂ} (hq : q ≠ 0) (hy : y ≠ 0) (C : Matrix Site Site ℂ)
    (h : ∀ i, C * dualE (-q) y i = barE (-y/q) i * C) : C = 0 := by
  apply no_reversed_intertwiner (div_ne_zero (neg_ne_zero.mpr hy) hq)
  intro i
  simpa only [dual_generator, div_neg] using h i

end Toda.Transmit
