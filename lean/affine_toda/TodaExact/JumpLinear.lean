module

public import TodaExact.Jump

/-! From the nonlinear defect conditions in light-cone form to the matching rows. -/
@[expose] public section
noncomputable section
namespace Toda.Jump
open scoped Real
open Complex

/-- Sine force evaluated on a variation of the vacuum value v in direction w.
c is −σm in the plus equation and m/σ in the minus equation. -/
def force (β c v w z : ℂ) := (2*c/β)*sin ((β/2)*(z*w+v))

theorem force_derivative {β : ℂ} (hβ : β ≠ 0) (c v w : ℂ) :
    HasDerivAt (force β c v w) (c*cos ((β/2)*v)*w) 0 := by
  have e := (((((hasDerivAt_id' (0:ℂ)).mul_const w).add_const v).const_mul
    (β/2)).csin.const_mul (2*c/β))
  simp only [zero_mul, zero_add, one_mul] at e
  convert e using 1
  · rfl
  field_simp

/-- The light-cone derivatives acting on the mode ansatz at x=t=0 match
the directional derivatives of the two nonlinear right hand sides. -/
def linearized (β v : ℂ) (m θ : ℝ) (γ κ A B : ℂ) : Prop :=
  (γ+κ)*A - (γ-κ)*B =
    deriv (force β (-((m * Real.exp (-θ) : ℝ):ℂ)) v (A+B)) 0 ∧
  (γ-κ)*A + (γ+κ)*B =
    deriv (force β ((m * Real.exp θ : ℝ):ℂ) (-v) (A-B)) 0

theorem odd_linearization {β : ℂ} (hβ : β ≠ 0) (m θ : ℝ) (γ κ A B : ℂ) :
    linearized β (2*π/β) m θ γ κ A B ↔ rows m θ γ κ A B := by
  unfold linearized rows
  rw [(force_derivative hβ _ _ _).deriv, (force_derivative hβ _ _ _).deriv, mul_neg _ (2*π/β),
    cos_neg, show β/2*(2*π/β) = (π:ℂ) by field_simp, cos_pi]
  constructor <;> intro h <;> constructor
  · linear_combination h.1
  · linear_combination h.2
  · linear_combination h.1
  · linear_combination h.2

theorem even_linearization {β : ℂ} (hβ : β ≠ 0) (m θ : ℝ) (γ κ A B : ℂ) :
    linearized β 0 m θ γ κ A B ↔ rows (-m) θ γ κ A B := by
  unfold linearized rows
  rw [(force_derivative hβ _ _ _).deriv, (force_derivative hβ _ _ _).deriv]
  simp only [neg_zero, mul_zero, cos_zero, neg_mul, ofReal_neg]
  constructor <;> intro h <;> constructor
  · linear_combination h.1
  · linear_combination h.2
  · linear_combination h.1
  · linear_combination h.2

def wave (A γ k : ℂ) (x t : ℝ) := A * exp (γ*t + k*x)

theorem wave_derivatives (A γ k : ℂ) (x t : ℝ) :
    HasDerivAt (wave A γ k x) (γ * wave A γ k x t) t ∧
    HasDerivAt (fun y => wave A γ k y t) (k * wave A γ k x t) x := by
  constructor
  · have e := ((((hasDerivAt_id' t).ofReal_comp.const_mul γ).add_const (k*x)).cexp.const_mul A)
    convert e using 1
    · rfl
    simp only [wave, ofReal_one, mul_one]
    ring
  · have e := ((((hasDerivAt_id' x).ofReal_comp.const_mul k).const_add (γ*t)).cexp.const_mul A)
    convert e using 1
    · rfl
    simp only [wave, ofReal_one, mul_one]
    ring

/-- Removing the common time factor at the defect is reversible. -/
theorem matching_all_times (μ θ : ℝ) (γ κ A B : ℂ) (t : ℝ) :
    rows μ θ γ κ (wave A γ κ 0 t) (wave B γ (-κ) 0 t) ↔ rows μ θ γ κ A B := by
  simp only [wave, ofReal_zero, mul_zero, add_zero, rows, ← mul_assoc, ← add_mul,
    mul_eq_zero, exp_ne_zero, or_false]

end Toda.Jump
