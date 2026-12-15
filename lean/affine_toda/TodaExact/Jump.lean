module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.FieldSimp

/-! Localized modes of a type I₋ jump, prp-sgd-odd-jump. -/
@[expose] public section
noncomputable section
namespace Toda.Jump
open scoped Real
open Complex

def decay (m θ : ℝ) := m * Real.cosh θ
def rate (m θ : ℝ) := m * Real.sinh θ

theorem rates (m θ : ℝ) :
    decay m θ - rate m θ = m * Real.exp (-θ) ∧
    decay m θ + rate m θ = m * Real.exp θ := by
  simp only [decay, rate, ← mul_sub, ← mul_add, Real.cosh_sub_sinh, Real.cosh_add_sinh,
    and_self]

theorem shell (m θ : ℝ) :
    (decay m θ : ℂ)^2 = (rate m θ : ℂ)^2 + (m:ℂ)^2 := by
  have e : (Real.cosh θ : ℂ)^2 - (Real.sinh θ : ℂ)^2 = 1 := by
    exact_mod_cast Real.cosh_sq_sub_sinh_sq θ
  unfold decay rate
  simp only [ofReal_mul]
  linear_combination (m:ℂ)^2 * e

/-- The two light-cone rows use signed mass μ, equal to m for an odd jump and −m
for an even jump. The physical bulk mass squared is unchanged. -/
def rows (μ θ : ℝ) (γ κ A B : ℂ) : Prop :=
  (γ+κ-((μ * Real.exp (-θ) : ℝ):ℂ))*A + (-γ+κ-((μ * Real.exp (-θ) : ℝ):ℂ))*B = 0 ∧
  (γ-κ+((μ * Real.exp θ : ℝ):ℂ))*A + (γ+κ-((μ * Real.exp θ : ℝ):ℂ))*B = 0

def mode (μ θ : ℝ) (γ κ A B : ℂ) : Prop :=
  0 < κ.re ∧ κ^2 = γ^2 + (μ:ℂ)^2 ∧ (A ≠ 0 ∨ B ≠ 0) ∧ rows μ θ γ κ A B

theorem determinant (μ θ : ℝ) (γ κ : ℂ) (h : κ^2 = γ^2 + (μ:ℂ)^2) :
    let u := ((μ * Real.exp (-θ) : ℝ):ℂ)
    let v := ((μ * Real.exp θ : ℝ):ℂ)
    (γ+κ-u)*(γ+κ-v) - (-γ+κ-u)*(γ-κ+v) = 4*κ*(κ-decay μ θ) := by
  dsimp only
  rw [← (rates μ θ).1, ← (rates μ θ).2, ofReal_sub, ofReal_add]
  linear_combination 2 * shell μ θ - 2 * h

private theorem singular {a b c d A B : ℂ} (h : A ≠ 0 ∨ B ≠ 0)
    (e : a*A + b*B = 0 ∧ c*A + d*B = 0) : a*d - b*c = 0 := by
  rcases h with hA | hB
  · apply (mul_eq_zero.mp (show (a*d-b*c)*A = 0 by linear_combination d*e.1 - b*e.2)).resolve_right hA
  · apply (mul_eq_zero.mp (show (a*d-b*c)*B = 0 by linear_combination a*e.2 - c*e.1)).resolve_right hB

theorem forced_decay {μ θ : ℝ} {γ κ A B : ℂ} (h : mode μ θ γ κ A B) :
    κ = (decay μ θ : ℂ) := by
  have hk : κ ≠ 0 := fun e => by simpa [e] using h.1
  have d := determinant μ θ γ κ h.2.1
  dsimp only at d
  rw [singular h.2.2.1 h.2.2.2] at d
  exact sub_eq_zero.mp ((mul_eq_zero.mp d.symm).resolve_left (mul_ne_zero (by norm_num) hk))

theorem even_excluded {m : ℝ} (hm : 0 < m) (θ : ℝ) (γ κ A B : ℂ) :
    ¬ mode (-m) θ γ κ A B := by
  intro h
  have hp := h.1
  rw [forced_decay h, ofReal_re, decay] at hp
  exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hm.le)
    (Real.cosh_pos θ).le)) hp

theorem positive_rows (m θ : ℝ) (A B : ℂ) :
    rows m θ (rate m θ) (decay m θ) A B ↔ (rate m θ : ℂ)*A = 0 := by
  unfold rows
  rw [← (rates m θ).1, ← (rates m θ).2, ofReal_add, ofReal_sub]
  constructor
  · intro h
    linear_combination h.1 / 2
  · intro h
    constructor <;> linear_combination 2*h

theorem negative_rows (m θ : ℝ) (A B : ℂ) :
    rows m θ (-(rate m θ : ℂ)) (decay m θ) A B ↔ (rate m θ : ℂ)*B = 0 := by
  unfold rows
  rw [← (rates m θ).1, ← (rates m θ).2, ofReal_add, ofReal_sub]
  constructor
  · intro h
    linear_combination h.1 / 2
  · intro h
    constructor
    · linear_combination 2*h
    · linear_combination -2*h

/-- Complete classification including the nonzero amplitude requirement and
both directions of the implication. At θ=0 both amplitude conditions disappear. -/
theorem odd_modes {m : ℝ} (hm : 0 < m) (θ : ℝ) (γ κ A B : ℂ) :
    mode m θ γ κ A B ↔ κ = (decay m θ : ℂ) ∧ (A ≠ 0 ∨ B ≠ 0) ∧
      ((γ = (rate m θ : ℂ) ∧ (θ = 0 ∨ A = 0)) ∨
       (γ = -(rate m θ : ℂ) ∧ (θ = 0 ∨ B = 0))) := by
  have z : (rate m θ : ℂ) = 0 ↔ θ = 0 := by
    rw [ofReal_eq_zero]
    simp [rate, hm.ne']
  have k : 0 < (decay m θ : ℂ).re := mul_pos hm (Real.cosh_pos θ)
  constructor
  · intro h
    obtain rfl := forced_decay h
    refine ⟨rfl, h.2.2.1, ?_⟩
    have e := add_right_cancel ((h.2.1).symm.trans (shell m θ))
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp e with rfl | rfl
    · exact .inl ⟨rfl, by simpa only [mul_eq_zero, z] using (positive_rows m θ A B).mp h.2.2.2⟩
    · exact .inr ⟨rfl, by simpa only [mul_eq_zero, z] using (negative_rows m θ A B).mp h.2.2.2⟩
  · rintro ⟨rfl, h, ⟨rfl, a⟩ | ⟨rfl, b⟩⟩
    · exact ⟨k, shell m θ, h, (positive_rows m θ A B).mpr (by rwa [mul_eq_zero, z])⟩
    · exact ⟨k, by rw [neg_sq, shell], h, (negative_rows m θ A B).mpr (by rwa [mul_eq_zero, z])⟩

theorem odd_spectrum {m : ℝ} (hm : 0 < m) (θ : ℝ) (γ κ : ℂ) :
    (∃ A B, mode m θ γ κ A B) ↔
      κ = (decay m θ : ℂ) ∧ (γ = (rate m θ : ℂ) ∨ γ = -(rate m θ : ℂ)) := by
  simp_rw [odd_modes hm]
  constructor
  · rintro ⟨_, _, hk, _, ⟨e, _⟩ | ⟨e, _⟩⟩
    · exact ⟨hk, .inl e⟩
    · exact ⟨hk, .inr e⟩
  · rintro ⟨hk, e | e⟩
    · exact ⟨0, 1, hk, .inr one_ne_zero, .inl ⟨e, .inr rfl⟩⟩
    · exact ⟨1, 0, hk, .inl one_ne_zero, .inr ⟨e, .inr rfl⟩⟩

theorem static_kernel (m : ℝ) :
    {p : ℂ × ℂ | rows m 0 0 m p.1 p.2} = Set.univ ∧
      Module.finrank ℂ (ℂ × ℂ) = 2 := by
  constructor
  · ext p
    simp [rows]
  · simp [Module.finrank_prod]

end Toda.Jump
