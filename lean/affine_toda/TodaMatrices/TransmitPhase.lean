module

public import TodaMatrices.Transmit
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv

/-! Defect crossing at physical rapidities and arbitrary charge offsets. -/
@[expose] public section
noncomputable section
namespace Toda.Transmit
open Complex
open scoped Real

abbrev Charge := Site → ℝ

/-- Q includes the offset s. A logarithm L fixes the convention for fractional powers. -/
def phase (L : ℂ) (Q : Charge) : Phase := fun i => exp (L * Q i)

theorem phase_total (L : ℂ) (Q : Charge) :
    phase L Q 0 * phase L Q 1 * phase L Q 2 = exp (L * (↑(∑ i, Q i) : ℂ)) := by
  rw [Fin.sum_univ_three]
  simp only [phase, ← exp_add, ofReal_add, mul_add]

theorem phase_input (L : ℂ) (Q : Charge) (i : Site) (d : ℝ) :
    incoming (phase L Q) (exp (L*d)) i = phase L (fun k => Q k + if k = i then d else 0) := by
  funext k
  by_cases h : k = i
  · simp [incoming, phase, h, mul_add, exp_add, mul_comm]
  · simp [incoming, phase, h]

/-- Each column has neutral defect charge, so the full three-step phase of eq-dt-tvbar is one. -/
theorem neutral_column (L : ℂ) (Q : Charge) (i : Site) (d : ℝ) (h : ∑ k, Q k = -d) :
    ∏ k, incoming (phase L Q) (exp (L*d)) i k = 1 := by
  rw [phase_input, Fin.prod_univ_three, phase_total, Finset.sum_add_distrib, h]
  simp

def spectral (ω : ℝ) (θ θd : ℂ) := exp ((ω:ℂ) * (θ - θd - I*π/2))

theorem spectral_shift (ω : ℝ) (θ θd : ℂ) {q : ℂ} (hq : q = -exp (-I*π*ω)) :
    spectral ω (θ - I*π) θd = -q * spectral ω θ θd := by
  rw [hq, neg_neg, spectral, spectral, ← exp_add]
  congr 1
  ring

theorem physical_I (ω : ℝ) (θ θd L : ℂ) (hq : exp L = -exp (-I*π*ω))
    (Q : Charge) (hQ : ∑ i, Q i = -1) (h : cI (exp L) (spectral ω θ θd) ≠ 0) :
    crossed vector (spectral ω θ θd) (phase L Q) (exp L) =
      cI (exp L) (spectral ω θ θd) • (block anti (spectral ω (θ-I*π) θd) (phase L Q) (exp L))⁻¹ := by
  rw [spectral_shift ω θ θd hq]
  refine crossing_I (a := phase L Q) (exp_ne_zero L) (fun i => exp_ne_zero (L*Q i)) ?_ h
  rw [phase_total, hQ]
  simp [exp_neg]

theorem physical_II (ω : ℝ) (θ θd L : ℂ) (hq : exp L = -exp (-I*π*ω))
    (Q : Charge) (hQ : ∑ i, Q i = 1) (h : cII (exp L) (spectral ω θ θd) ≠ 0) :
    crossed anti (spectral ω θ θd) (phase L Q) (exp L)⁻¹ =
      cII (exp L) (spectral ω θ θd) • (block vector (spectral ω (θ-I*π) θd) (phase L Q) (exp L)⁻¹)⁻¹ := by
  rw [spectral_shift ω θ θd hq]
  refine crossing_II (a := phase L Q) (exp_ne_zero L) (fun i => exp_ne_zero (L*Q i)) ?_ h
  rw [phase_total, hQ]
  simp

end Toda.Transmit
