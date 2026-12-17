module

public import TodaClassical.Hirota
public import Mathlib.GroupTheory.SpecificGroups.Cyclic

/-! Action on the one-soliton tau function and the orbit of its cyclic phase. -/
@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex Toda.Classical ZMod AddChar
open scoped ComplexConjugate

variable {h : ℕ} [NeZero h]

theorem wave_conjugate (a j : ZMod h) : wave (-a) j = conj (wave a j) := by
  rw [wave, wave, neg_mul, map_neg_eq_inv, phase_exp, ← exp_conj, ← exp_neg,
    map_mul, map_mul, conj_ofNat, conj_ofReal, conj_I, mul_neg]

theorem tau_conjugate (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    tau (-a) j m (conj θ) (conj ξ) x t = conj (tau a j m θ ξ x t) := by
  simp only [tau, pulse, conjugate_mass, wave_conjugate, map_add, map_one, map_mul,
    ← exp_conj, conj_ofReal, map_sub, cosh_conj, sinh_conj]

theorem tau_regular (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    tau (-a) j m (conj θ) (conj ξ) x t ≠ 0 ↔ tau a j m θ ξ x t ≠ 0 := by
  rw [tau_conjugate]
  simp

/-- The orbit of phases of the actual cyclic tau functions. Its interpretation
as a count of distinct topological charges requires a separate argument. -/
theorem phase_orbit (a : ZMod h) :
    Nat.card (Set.range (wave a)) = h / Nat.gcd a.val h := by
  have e : Set.range (wave a) =
      stdAddChar '' (AddSubgroup.zmultiples a : Set (ZMod h)) := by
    ext z
    constructor
    · rintro ⟨j, rfl⟩
      refine ⟨a*j, AddSubgroup.mem_zmultiples_iff.mpr ⟨(j.val : ℤ), ?_⟩, rfl⟩
      rw [zsmul_eq_mul, Int.cast_natCast, ZMod.natCast_zmod_val, mul_comm]
    · rintro ⟨x, hx, rfl⟩
      obtain ⟨n,rfl⟩ := AddSubgroup.mem_zmultiples_iff.mp hx
      refine ⟨(n : ZMod h), ?_⟩
      rw [wave, zsmul_eq_mul, mul_comm]
  rw [e, Nat.card_image_of_injective injective_stdAddChar]
  change Nat.card (AddSubgroup.zmultiples a) = _
  rw [Nat.card_zmultiples, ← ZMod.natCast_zmod_val a, ZMod.addOrderOf_coe _ (NeZero.ne h),
    ZMod.natCast_zmod_val, Nat.gcd_comm]

theorem static_a3 : Nat.card (Set.range (wave (2 : ZMod 4))) = 2 := by
  rw [phase_orbit]
  decide

end Toda.Theta
