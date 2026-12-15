module

public import TodaContinuum.TransformBound
public import TodaContinuum.TransformTail
public import TodaContinuum.Physical
public import TodaResolvent.RegularReal

/-! The Fourier matrix diagonalizes the limiting operator. For nonnegative
energy the constant coordinate is open or at threshold. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
open Toda.Classical (wave particleMass wave_basis_independent)
open Toda.Regular (matrix Species)
open Toda.Cyclic (single)
variable {h : ℕ} [NeZero h] {m E : ℝ} {a : ZMod h} {ξ : ℂ}

def modes (h : ℕ) [NeZero h] : Matrix (ZMod h) (ZMod h) ℂ := Matrix.of fun i b => wave b i

theorem nonsingular (h : ℕ) [NeZero h] : IsUnit (modes h).det :=
  (modes h).isUnit_iff_isUnit_det.mp (linearIndependent_col_iff_isUnit.mp (wave_basis_independent h))

def rate (m E : ℝ) (b : ZMod h) : ℂ :=
  if E < particleMass m b ^ 2 then Real.sqrt (particleMass m b ^ 2 - E)
  else Complex.I * Real.sqrt (E - particleMass m b ^ 2)

omit [NeZero h] in
theorem sign (m E : ℝ) (b : ZMod h) : 0 ≤ (rate m E b).re ∧
    (0 < (rate m E b).re ↔ E < particleMass m b ^ 2) := by
  unfold rate
  split
  · rename_i lt
    simpa only [Complex.ofReal_re] using
      And.intro (Real.sqrt_nonneg _) (iff_of_true (Real.sqrt_pos.mpr (sub_pos.mpr lt)) lt)
  · rename_i ge
    simp [ge]

omit [NeZero h] in
theorem dispersion (m E : ℝ) (b : ZMod h) :
    (E:ℂ) + rate m E b ^ 2 = (particleMass m b:ℂ)^2 := by
  unfold rate
  split
  · rename_i lt
    rw [← Complex.ofReal_pow,Real.sq_sqrt (sub_nonneg.mpr lt.le),Complex.ofReal_sub,
      Complex.ofReal_pow,add_sub_cancel]
  · rename_i ge
    rw [mul_pow,Complex.I_sq,← Complex.ofReal_pow,Real.sq_sqrt (sub_nonneg.mpr (le_of_not_gt ge)),
      Complex.ofReal_sub,Complex.ofReal_pow]
    ring

theorem diagonalize (h : ℕ) [NeZero h] (m E : ℝ) :
    (modes h)⁻¹ * Physical.free h m * modes h =
      diagonal (fun b => (E:ℂ) + rate m E b ^ 2) := by
  let D : Matrix (ZMod h) (ZMod h) ℂ := diagonal fun b => (E:ℂ) + rate m E b ^ 2
  have e : Physical.free h m * modes h = modes h * D := by
    ext i b
    unfold D
    rw [Matrix.mul_apply,mul_diagonal,dispersion,mul_comm (modes h i b)]
    exact Physical.eigen m b i
  rw [Matrix.mul_assoc,e,← Matrix.mul_assoc,nonsing_inv_mul _ (nonsingular h),one_mul]

theorem count (m : ℝ) (he : 0 ≤ E) :
    Fintype.card (Closed (rate (h := h) m E)) = Fintype.card (Species h m E) := by
  have eq (b : ZMod h) : 0 < (rate m E b).re ↔ b ≠ 0 ∧ E < particleMass m b ^ 2 := by
    rw [(sign m E b).2]
    refine ⟨fun hlt => ⟨?_,hlt⟩,And.right⟩
    rintro rfl
    simp [particleMass,Toda.Classical.angle] at hlt
    exact he.not_gt hlt
  exact Fintype.card_congr (Equiv.subtypeEquivRight eq)

theorem incoming (hm : 0 < m) (ha : a ≠ 0) (he : 0 ≤ E)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    LeftBound (matrix m a ξ) E (Fintype.card (Species h m E)) := by
  rw [← count m he]
  exact bound (mul_nonsing_inv _ (nonsingular h)) (Physical.potential hm ha reg)
    (exponential (Physical.exponential hm ha reg) (diagonalize h m E)) (fun i => (sign m E i).1)

end Toda.Modal
