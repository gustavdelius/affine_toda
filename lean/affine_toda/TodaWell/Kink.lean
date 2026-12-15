module

public import TodaWell.Plane
public import TodaWell.WavesBase
public import TodaClassical.Degeneracy
public import TodaContinuum.PhysicalWeight

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Classical (wave masses_h2 wave_mem pulse tau)
open Toda.Cyclic (single)
open Toda.Probe (weight)

def shift : ℂ := ↑Real.pi / 2 * I

theorem mode_zero : wave (1 : ZMod 2) 0 = 1 := by simp [wave]

theorem mode_one : wave (1 : ZMod 2) 1 = -1 := by
  have e : ∑ j, wave (1 : ZMod 2) j = 0 := wave_mem one_ne_zero
  rw [two_sum,mode_zero,add_comm] at e
  exact eq_neg_of_add_eq_zero_left e

theorem kink_tau (a x : ℝ) (j : ZMod 2) :
    single (a/2) 1 shift j x = 1 + wave 1 j * (↑(Real.exp (a*x)) * I) := by
  simp [single,tau,pulse,masses_h2,shift,exp_add,exp_pi_div_two_mul_I]
  left; congr 1; ring

theorem kink_regular (a : ℝ) (j : ZMod 2) (x : ℝ) : single (a/2) 1 shift j x ≠ 0 := by
  intro h
  have p := congrArg Complex.re h
  rcases two_cases j with rfl|rfl <;> simp [kink_tau,mode_zero,mode_one,-ofReal_exp,-ofReal_mul] at p

theorem well_shape (a x : ℝ) :
    potential a x = -8*a^2 * Real.exp (a*x)^2 / (1+Real.exp (a*x)^2)^2 := by
  rw [potential,Real.cosh_eq,Real.exp_neg]
  have p := Real.exp_pos (a*x)
  field_simp
  ring

theorem weight_sum_aux (a r : ℂ) (h : 1+r^2 ≠ 0) :
    2 * ((a/2)^2 - r * (a^2 * I * (1+r*I)⁻¹^2) +
      ((a/2)^2 + r * (a^2 * I * (1-r*I)⁻¹^2))) =
      a^2 + -8*a^2*r^2/(1+r^2)^2 := by
  have e : (1+r*I)*(1-r*I) = 1+r^2 := by
    rw [← sq_sub_sq,mul_pow,I_sq]
    ring
  obtain ⟨l,u⟩ := mul_ne_zero_iff.mp (e.symm ▸ h : (1+r*I)*(1-r*I) ≠ 0)
  rw [← e]
  field_simp
  ring_nf
  simp [I_sq]
  ring

theorem weight_sum (a x : ℝ) :
    2 * (weight (a/2 : ℝ) (single (a/2) (1 : ZMod 2) shift) 0 x +
      weight (a/2 : ℝ) (single (a/2) (1 : ZMod 2) shift) 1 x) =
    ↑(a^2 + potential a x) := by
  have e (j : ZMod 2) := eq_add_of_sub_eq (Physical.weight_formula (kink_regular a) j x)
  have h : (1:ℂ)+↑(Real.exp (a*x))^2 ≠ 0 := by
    rw [← ofReal_pow,← ofReal_one,← ofReal_add]
    exact ofReal_ne_zero.mpr (by positivity)
  rw [e 0,e 1,well_shape]
  simp only [Physical.amp,masses_h2,mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0),mode_zero,
    mode_one,kink_tau,ofReal_add,ofReal_div,ofReal_mul,ofReal_neg,ofReal_pow,ofReal_one,
    ofReal_ofNat,show exp shift = I from exp_pi_div_two_mul_I,one_mul,neg_one_mul]
  refine Eq.trans ?_ (weight_sum_aux a ↑(Real.exp (a*x)) h)
  ring

end Toda.Well
