module

public import TodaResolvent.RegularReal

/-! Every nonpositive real energy avoids the physical pole energies.
Only the translation channel can contribute there. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Complex
open scoped Real
variable {h : ℕ} [NeZero h] {m E : ℝ} {a : ZMod h}

theorem clear_nonpos (hm : 0 < m) (ha : a ≠ 0) (he : E ≤ 0) : Regular.Clear m a E := by
  intro b hb hp eq
  have c : κ m a b ≤ particleMass m b :=
    mul_le_of_le_one_right (particle_positive hb hm).le (Real.cos_le_one _)
  have p := (gap_positive m a b hm ha hb).trans_le c
  have q : E < particleMass m b ^ 2 - pole m a b ^ 2 :=
    he.trans_lt (sub_pos.mpr (sq_lt_sq' (by linarith) p))
  exact q.ne (ofReal_injective eq)

omit [NeZero h] in
theorem rate_energy {b : ZMod h} (e : Regular.rate m b E = κ m a b) :
    E = energy m a b := by
  have p := Regular.dispersion m b E
  rw [e,← ofReal_pow,← ofReal_pow,← ofReal_sub] at p
  exact ofReal_injective p.symm

omit [NeZero h] in
theorem order_neg (m : ℝ) (a : ZMod h) (he : E < 0) (b : Regular.Species h m E) :
    Regular.order m a b.val E = 0 := by
  unfold Regular.order
  apply ite_eq_right
  intro e
  have p := rate_energy e
  rw [energy_sine] at p
  exact he.not_ge (p.symm ▸ (by positivity : 0 ≤ particleMass m b.val ^ 2 *
    Real.sin (angle a - angle b.val)^2))

theorem order_zero (hm : 0 < m) (a : ZMod h) (b : Regular.Species h m 0) :
    Regular.order m a b.val 0 = if b.val = a then 1 else 0 := by
  by_cases e : b.val = a
  · have r := Folded.kappa_at (particle_positive b.property.1 hm) (particleMass m b.val)
    rw [sub_self] at r
    rw [Regular.order,ite_eq_left e,ite_eq_left]
    rw [Regular.rate,r,← e,κ,sub_self,Real.cos_zero,mul_one]
  · rw [Regular.order,ite_eq_right e,ite_eq_right]
    intro t
    have s : Real.sin (angle a - angle b.val) ≠ 0 := by
      have p := particle_positive (sub_ne_zero.mpr e) (show (0:ℝ) < 1 by norm_num)
      unfold particleMass at p
      rcases wrapping a b.val with l|l
      · rw [show angle (b.val-a) = -(angle a - angle b.val) by linarith,Real.sin_neg] at p
        linarith
      · rw [show angle (b.val-a) = π - (angle a - angle b.val) by linarith,Real.sin_pi_sub] at p
        linarith
    have p : 0 = energy m a b.val := rate_energy (E := 0) (by rwa [ofReal_zero])
    rw [energy_sine] at p
    exact (mul_ne_zero (pow_ne_zero 2 (particle_positive b.property.1 hm).ne')
      (pow_ne_zero 2 s)) p.symm

end Toda.Physical
