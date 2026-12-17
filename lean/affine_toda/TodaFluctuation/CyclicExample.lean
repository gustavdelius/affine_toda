module

public import TodaFluctuation.CyclicOrder

/-! Exact a₄ kinematics. The example has a positive matched pole and
a growing transmitted mode strictly below every mass threshold. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical
open scoped Real
variable (m : ℝ)

private theorem angles :
    angle (1 : ZMod 5) = π/5 ∧ angle (2 : ZMod 5) = 2*(π/5) := by
  unfold angle
  rw [show (1 : ZMod 5).val = 1 by decide, show (2 : ZMod 5).val = 2 by decide]
  push_cast
  constructor <;> ring

private theorem trigonometry :
    Real.sin (π/5)^2 = (5-√5)/8 ∧ Real.sin (2*(π/5))^2 = (5+√5)/8 ∧
    Real.cos (2*(π/5)) = (√5-1)/4 := by
  have sq : (√5)^2 = 5 := Real.sq_sqrt (by norm_num)
  have c : Real.cos (2*(π/5)) = (√5-1)/4 := by
    rw [Real.cos_two_mul, Real.cos_pi_div_five]
    linarith
  refine ⟨?_,?_,c⟩
  · rw [Real.sin_sq, Real.cos_pi_div_five]
    linarith
  · rw [Real.sin_sq, c]
    linarith

theorem a4_energy : energy m (1 : ZMod 5) 2 = 5/4*m^2 := by
  rw [energy_sine, particleMass, angles.1, angles.2, mul_pow,
    show π/5-2*(π/5) = -(π/5) by ring, Real.sin_neg, neg_sq, trigonometry.1, trigonometry.2.1]
  linear_combination -(m^2/16) * Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)

theorem a4_threshold (hm : 0 < m) (b : ZMod 5) (hb : b ≠ 0) :
    5/4*m^2 < particleMass m (1 : ZMod 5) ^ 2 ∧ particleMass m (1 : ZMod 5) ^ 2 ≤ particleMass m b ^ 2 := by
  have t : 5/4*m^2 < particleMass m (1 : ZMod 5)^2 := by
    rw [particleMass, angles.1, mul_pow, trigonometry.1]
    have i : √5 < 5/2 := by nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)]
    linarith [mul_lt_mul_of_pos_right i (sq_pos_of_pos hm)]
  have v : particleMass m (1 : ZMod 5)^2 ≤ particleMass m (2 : ZMod 5)^2 := by
    rw [particleMass, particleMass, angles.1, angles.2, mul_pow (2*m), mul_pow (2*m), trigonometry.1,
      trigonometry.2.1]
    exact mul_le_mul_of_nonneg_left (by linarith [Real.sqrt_nonneg 5]) (sq_nonneg _)
  refine ⟨t, ?_⟩
  have all : ∀ c : ZMod 5, c ≠ 0 → c = 1 ∨ c = -1 ∨ c = 2 ∨ c = -2 := by decide
  rcases all b hb with rfl|rfl|rfl|rfl
  · exact le_rfl
  · rw [conjugate_mass]
  · exact v
  · rw [conjugate_mass]
    exact v

theorem a4_growth (hm : 0 < m) :
    signTest (1 : ZMod 5) 2 < 0 ∧ 0 < κ m (1 : ZMod 5) 2 ∧
    0 < pole m (1 : ZMod 5) 1 ∧
    particleMass m (1 : ZMod 5)^2 - pole m (1 : ZMod 5) 1 ^ 2 = 5/4*m^2 := by
  have s : signTest (1 : ZMod 5) 2 < 0 := by
    rw [signTest, angles.1, angles.2, show π/5-2*(π/5) = -(π/5) by ring,
      trigonometry.2.2, Real.sin_neg]
    have t : 1 < √5 := by nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num), Real.sqrt_nonneg 5]
    exact mul_neg_of_pos_of_neg (by linarith) (neg_neg_of_pos
      (Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])))
  have p := growing_pole m (1 : ZMod 5) 2 hm (by decide) (by decide) s
  rw [show (2 : ZMod 5) - 1 = 1 by decide, a4_energy] at p
  exact ⟨s, lt_trans p.1 (by
    have q := (complementary m (1 : ZMod 5) 2).1
    rw [show (2 : ZMod 5) - 1 = 1 by decide] at q
    linarith [particle_positive (show (1 : ZMod 5) ≠ 0 by decide) hm]), p.1, p.2.1⟩

end Toda.Cyclic
