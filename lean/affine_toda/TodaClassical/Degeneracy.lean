module

public import TodaClassical.Spectrum

/-! The cyclic mass spectrum has exactly the charge-conjugate degeneracies. -/

@[expose] public section
open ZMod AddChar
open scoped Real
noncomputable section
namespace Toda.Classical

variable {h : ℕ} [NeZero h]

private theorem phase_pair {z w : ℂ} (hz : z ≠ 0) (hw : w ≠ 0)
    (e : 2-z-z⁻¹ = 2-w-w⁻¹) : z = w ∨ z = w⁻¹ := by
  have f : (z-w)*(z-w⁻¹) = z*((2-w-w⁻¹)-(2-z-z⁻¹)) := by
    field_simp
    ring
  rw [e, sub_self, mul_zero] at f
  exact (mul_eq_zero.mp f).imp sub_eq_zero.mp sub_eq_zero.mp

/-- This includes the zero label and rules out any additional degeneracies. -/
theorem equal_mass_iff (a b : ZMod h) {m : ℝ} (hm : 0 < m) :
    particleMass m a = particleMass m b ↔ a = b ∨ a = -b := by
  constructor
  · intro he
    have hm' : (m : ℂ)^2 ≠ 0 := pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hm.ne')
    have ep := phase_pair (phase_ne a) (phase_ne b)
      (mul_left_cancel₀ hm' (by rw [dispersion, dispersion, he]))
    rw [← map_neg_eq_inv, injective_stdAddChar.eq_iff, injective_stdAddChar.eq_iff] at ep
    exact ep
  · rintro (rfl | rfl)
    · rfl
    exact conjugate_mass b m

omit [NeZero h] in
theorem zero_mode (m : ℝ) : particleMass m (0 : ZMod h) = 0 := by
  simp [particleMass, angle]

theorem rank_one_double_edge :
    (root (0 : ZMod 2) : ZMod 2 → ℝ) ⬝ᵥ root 1 = -2 := by
  rw [cartan]
  rw [show (1:ZMod 2)+1 = 0 by decide]
  norm_num

theorem masses_h2 (m : ℝ) : particleMass m (1 : ZMod 2) = 2*m := by
  rw [particleMass, angle, show (1 : ZMod 2).val = 1 by decide]
  norm_num [Real.sin_pi_div_two]

theorem masses_h3 (m : ℝ) :
    particleMass m (1 : ZMod 3) = Real.sqrt 3*m ∧
    particleMass m (2 : ZMod 3) = Real.sqrt 3*m := by
  rw [show (2 : ZMod 3) = -1 by decide, conjugate_mass]
  rw [particleMass, angle, show (1 : ZMod 3).val = 1 by decide]
  norm_num [Real.sin_pi_div_three]
  ring

theorem masses_h4 (m : ℝ) :
    particleMass m (1 : ZMod 4) = Real.sqrt 2*m ∧
    particleMass m (2 : ZMod 4) = 2*m ∧
    particleMass m (3 : ZMod 4) = Real.sqrt 2*m := by
  have hm : particleMass m (1 : ZMod 4) = Real.sqrt 2*m := by
    rw [particleMass, angle, show (1 : ZMod 4).val = 1 by decide]
    norm_num [Real.sin_pi_div_four]
    ring
  have he : angle (2 : ZMod 4) = π / 2 := by
    rw [angle, show (2 : ZMod 4).val = 2 by decide]
    push_cast
    ring
  rw [show (3 : ZMod 4) = -1 by decide, conjugate_mass, hm]
  simp [particleMass, he, Real.sin_pi_div_two]

end Toda.Classical

