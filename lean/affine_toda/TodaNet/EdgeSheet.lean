module

public import TodaContinuum.Limit

/-! The common sheet of the nonconstant Fourier channels has its
cut precisely at the lowest squared mass. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Toda.Classical Toda.CyclicLimit Complex
open scoped Real
variable {h : ℕ} [NeZero h] {m E : ℝ} {z : ℂ}

theorem two_le {a : ZMod h} (ha : a ≠ 0) : 2 ≤ h :=
  Nat.succ_le_of_lt (lt_of_le_of_lt (ZMod.val_pos.mpr ha) a.val_lt)

theorem min_le (hm : 0 < m) {b : ZMod h} (hb : b ≠ 0) :
    particleMass m (1 : ZMod h) ≤ particleMass m b := by
  have : Fact (1 < h) := ⟨two_le hb⟩
  have hh : 0 < (h : ℝ) := by exact_mod_cast NeZero.pos h
  have lo (i : ZMod h) (hi : i ≠ 0) : angle (1 : ZMod h) ≤ angle i := by
    have n : (1 : ℝ) ≤ i.val := by exact_mod_cast (show 1 ≤ i.val from ZMod.val_pos.mpr hi)
    rw [angle,angle,ZMod.val_one,Nat.cast_one]
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left n Real.pi_pos.le) hh.le
  have p : -(π / 2) ≤ angle (1 : ZMod h) := by
    exact le_trans (neg_nonpos.mpr (by positivity)) (by unfold angle; positivity)
  have step (i : ZMod h) (hi : i ≠ 0) (u : angle i ≤ π / 2) :
      particleMass m (1 : ZMod h) ≤ particleMass m i :=
    mul_le_mul_of_nonneg_left (Real.sin_le_sin_of_le_of_le_pi_div_two p u (lo i hi))
      (by positivity)
  rcases le_total (angle b) (π / 2) with u|u
  · exact step b hb u
  have e : angle (-b) = π - angle b := by
    rw [angle,angle,ZMod.neg_val,ite_eq_right hb,Nat.cast_sub b.val_lt.le]
    field_simp
  rw [← conjugate_mass b m]
  exact step (-b) (neg_ne_zero.mpr hb) (by linarith)

theorem threshold_le (hm : 0 < m) {b : ZMod h} (hb : b ≠ 0) :
    particleMass m (1 : ZMod h) ^ 2 ≤ particleMass m b ^ 2 := by
  have : Fact (1 < h) := ⟨two_le hb⟩
  exact pow_le_pow_left₀ (particle_positive one_ne_zero hm).le (min_le hm hb) _

omit [NeZero h] in
theorem slit_iff (r : ℝ) (z : ℂ) :
    (r : ℂ)^2 - z ∈ slitPlane ↔ z.re < r^2 ∨ z.im ≠ 0 := by
  simp only [mem_slitPlane_iff,← ofReal_pow,sub_re,ofReal_re,sub_pos,sub_im,ofReal_im,
    zero_sub,neg_ne_zero]

theorem sheet_iff (hm : 0 < m) (hh : 2 ≤ h) :
    z ∈ sheet h m ↔ z.re < particleMass m (1 : ZMod h) ^ 2 ∨ z.im ≠ 0 := by
  have : Fact (1 < h) := ⟨hh⟩
  constructor
  · intro hz
    exact (slit_iff _ z).mp (Set.mem_iInter.mp hz (⟨1,one_ne_zero⟩ : Particle h))
  · intro hz
    refine Set.mem_iInter.mpr fun i => (slit_iff _ z).mpr ?_
    exact hz.imp_left fun u => u.trans_le (threshold_le hm i.property)

theorem real_mem_iff (hm : 0 < m) (hh : 2 ≤ h) :
    (E : ℂ) ∈ sheet h m ↔ E < particleMass m (1 : ZMod h) ^ 2 := by
  simp [sheet_iff hm hh]

theorem sheet_eq (hm : 0 < m) (hh : 2 ≤ h) :
    sheet h m = (ofReal '' Set.Ici (particleMass m (1 : ZMod h) ^ 2))ᶜ := by
  ext w
  constructor
  · rintro hw ⟨r,hr,rfl⟩
    exact (not_lt.mpr hr) ((real_mem_iff hm hh).mp hw)
  · intro hw
    rw [sheet_iff hm hh]
    by_cases e : w.im = 0
    · left
      exact lt_of_not_ge fun u => hw ⟨w.re,u,Complex.ext rfl (by simp [e])⟩
    exact Or.inr e

end Toda.SimpleNet
