module

public import TodaClassical.Hirota
public import TodaAnalysis.JetsData
public import TodaSpectral.Collision

/-! Kinematics of the cyclic transmission factor in prp-an-zeros.
Work in the real exponential coordinate κ = i k and keep the full
meromorphic order when the physical k-coordinate is used. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical
open scoped Real
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h)

def κ := particleMass m b * Real.cos (angle a - angle b)
def pole := particleMass m b * Real.cos (angle a + angle b)
def energy := particleMass m b ^ 2 - κ m a b ^ 2
def signTest := Real.cos (angle b) * Real.sin (angle a - angle b)
def transmission (k : ℂ) := (Complex.I * k - κ m a b) / (Complex.I * k - pole m a b)

omit [NeZero h] in
theorem gap : κ m a b - particleMass m a = -2*m * signTest a b := by
  have e := Real.sin_add (angle a - angle b) (angle b)
  rw [sub_add_cancel] at e
  unfold κ particleMass signTest
  linear_combination -2*m * e

omit [NeZero h] in
theorem energy_sine : energy m a b = particleMass m b ^ 2 * Real.sin (angle a - angle b)^2 := by
  rw [energy, κ, mul_pow]
  linear_combination -(particleMass m b)^2 * Real.sin_sq_add_cos_sq (angle a - angle b)

theorem gap_positive (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) :
    pole m a b < κ m a b := by
  have i := particle_positive ha (show (0:ℝ) < 1 by norm_num)
  have j := particle_positive hb (show (0:ℝ) < 1 by norm_num)
  unfold particleMass at i j
  have pa : 0 < Real.sin (angle a) := by linarith
  have pb : 0 < Real.sin (angle b) := by linarith
  unfold pole κ
  apply mul_lt_mul_of_pos_left _ (particle_positive hb hm)
  rw [Real.cos_add, Real.cos_sub]
  linarith [mul_pos pa pb]

theorem wrapping : angle a + angle (b-a) = angle b ∨
    angle a + angle (b-a) = angle b + π := by
  have hh : (h:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne h
  have e : a + (b-a) = b := by abel
  unfold angle
  rcases lt_or_ge (a.val + (b-a).val) h with h₁|h₂
  · left
    have v := ZMod.val_add_of_lt h₁
    rw [e] at v
    rw [v, Nat.cast_add]
    ring
  · right
    have v := ZMod.val_add_val_of_le h₂
    rw [e] at v
    have c := congrArg (fun n : ℕ => (n:ℝ)) v
    simp only [Nat.cast_add] at c
    field_simp
    exact c

theorem complementary :
    pole m a (b-a) = κ m a b - particleMass m a ∧
    particleMass m (b-a)^2 - pole m a (b-a)^2 = energy m a b := by
  have sc : Real.sin (angle (b-a)) * Real.cos (angle a + angle (b-a)) =
      -Real.sin (angle a - angle b) * Real.cos (angle b) ∧
      Real.sin (angle (b-a)) * Real.sin (angle a + angle (b-a)) =
      -Real.sin (angle a - angle b) * Real.sin (angle b) := by
    rcases wrapping a b with e|e
    · rw [e, show angle (b-a) = -(angle a - angle b) by linarith, Real.sin_neg]
      exact ⟨rfl,rfl⟩
    · rw [e, show angle (b-a) = π - (angle a - angle b) by linarith,
        Real.sin_pi_sub, Real.sin_add_pi, Real.cos_add_pi]
      constructor <;> ring
  constructor
  · rw [gap, pole, particleMass, signTest]
    linear_combination 2*m*sc.1
  · have id (w y : ℝ) : w^2 - (w * Real.cos y)^2 = (w * Real.sin y)^2 := by
      linear_combination -w^2 * Real.sin_sq_add_cos_sq y
    rw [energy_sine, pole, id]
    unfold particleMass
    rw [mul_assoc, sc.2]
    ring

theorem opposite (ha : a ≠ 0) : angle (-a) = π - angle a := by
  rw [angle, angle, ZMod.neg_val, ite_eq_right ha, Nat.cast_sub a.val_lt.le]
  have hh : (h:ℝ) ≠ 0 := by exact_mod_cast NeZero.ne h
  field_simp

theorem conjugate_zero (hb : b ≠ 0) : κ m a (-b) = -pole m a b := by
  rw [κ, conjugate_mass, opposite b hb, show angle a - (π - angle b) =
    angle a + angle b - π by ring, Real.cos_sub_pi, pole, mul_neg]

theorem threshold_iff : Real.cos (angle b) = 0 ↔ 2*b.val = h := by
  have hh : 0 < (h:ℝ) := by exact_mod_cast NeZero.pos h
  have t : (b.val:ℝ) < h := by exact_mod_cast b.val_lt
  have bnd : angle b ∈ Set.Icc 0 π :=
    ⟨by unfold angle; positivity, (div_le_iff₀ hh).mpr (mul_le_mul_of_nonneg_left t.le Real.pi_pos.le)⟩
  have tt : π/2 ∈ Set.Icc 0 π := by constructor <;> linarith [Real.pi_pos]
  constructor
  · intro c
    have v := Real.strictAntiOn_cos.injOn bnd tt (c.trans Real.cos_pi_div_two.symm)
    rw [angle, div_eq_div_iff hh.ne' (by norm_num)] at v
    have eq : (2:ℝ) * b.val = h := mul_left_cancel₀ Real.pi_pos.ne' (by linarith)
    exact_mod_cast eq
  · intro c
    have eq : (2:ℝ) * b.val = h := by exact_mod_cast c
    have v : angle b = π/2 := by
      rw [angle, div_eq_div_iff hh.ne' (by norm_num), ← eq]
      ring
    rw [v, Real.cos_pi_div_two]

end Toda.Cyclic
