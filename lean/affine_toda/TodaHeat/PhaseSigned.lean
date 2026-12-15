module

public import TodaHeat.Phase
public import Mathlib.Basic.Real.Sign

/-! Opposite roots have opposite weights. A vanishing root contributes
neither an atom nor a continuum integral. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set Real Filter
variable {a t y : ℝ}

def atom (M a t : ℝ) := Real.sign a * exp (-t*(M^2-a^2))

theorem density_neg (M a t : ℝ) : density M (-a) t = -density M a t := by
  funext k
  simp [density,neg_div]

theorem atom_neg (M a t : ℝ) : atom M (-a) t = -atom M a t := by
  rw [atom,atom,Real.sign_neg,neg_sq,neg_mul]

theorem signed (M a : ℝ) (ht : 0 < t) :
    IntegrableOn (density M a t) (Ioi 0) ∧
    atom M a t + (∫ k in Ioi (0:ℝ), density M a t k) = Gauss.term M a t := by
  rcases lt_trichotomy a 0 with p|p|p
  · obtain ⟨i,h⟩ := evaluate M (neg_pos.mpr p) ht
    have e : atom M (-a) t + (∫ k in Ioi (0:ℝ), density M (-a) t k) = Gauss.term M (-a) t := by
      rw [atom,Real.sign_of_pos (neg_pos.mpr p),one_mul]
      exact h
    rw [density_neg] at i
    rw [atom_neg,density_neg,Gauss.term_neg] at e
    simp only [Pi.neg_apply,integral_neg,← neg_add,neg_inj] at e
    exact ⟨by simpa using i.neg,e⟩
  · subst a
    have d : density M 0 t = 0 := by ext; simp [density]
    rw [d]
    exact ⟨integrable_zero _ _ _,by simp [atom,Gauss.term_zero]⟩
  · rw [atom,Real.sign_of_pos p,one_mul]
    exact evaluate M p ht

end Toda.Phase
