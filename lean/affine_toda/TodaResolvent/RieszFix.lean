module

public import TodaResolvent.RieszContour

/-! The contour integral fixes every generalized eigenvector. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

theorem recurrence (h : OnCircle G R z r) (k : ℤ) {x y : E} (e : G x y) :
    moment R z r k y - moment R z r (k+1) x =
      -(2 * π * I)⁻¹ • ((∮ w in C(z,r), (w-z)^k) • x) := by
  rw [moment, moment, ← smul_sub, ← integral_sub (regular h k y) (regular h (k+1) x),
    ← circleIntegral.integral_smul_const]
  congr 1
  apply integral_congr h.pos.le
  intro w hw
  have a := (h.graph w hw x y).mp e
  rw [map_sub,map_smul] at a
  dsimp only
  rw [zpow_add₀ (puncture h hw), zpow_one, mul_smul, ← smul_sub, a]

theorem annihilate (h : OnCircle G R z r) {n : ℕ} {x : E} (u : tower G n x)
    (k : ℤ) (hk : k < 0) : moment R z r k x = 0 := by
  induction n generalizing x k with
  | zero =>
    change x = 0 at u
    simp [moment,u,circleIntegral]
  | succ n ih =>
    obtain ⟨y,e,b⟩ := u
    have eq := recurrence h (k-1) e
    rw [sub_add_cancel, integral_sub_zpow_of_ne (show k-1 ≠ -1 by omega),
      zero_smul, smul_zero, ih b (k-1) (by omega)] at eq
    exact (sub_eq_zero.mp eq).symm

theorem fixes (h : OnCircle G R z r) {n : ℕ} {x : E} (u : tower G n x) :
    projection R z r x = x := by
  cases n with
  | zero =>
    change x = 0 at u
    simp [u]
  | succ n =>
    obtain ⟨y,e,b⟩ := u
    have eq := recurrence h (-1) e
    have ne : (2 * π * I : ℂ) ≠ 0 :=
      mul_ne_zero (mul_ne_zero two_ne_zero (ofReal_ne_zero.mpr Real.pi_pos.ne')) I_ne_zero
    simp only [neg_add_cancel, annihilate h b (-1) (by decide), zero_moment h, zpow_neg_one,
      integral_sub_center_inv z h.pos.ne', neg_smul, inv_smul_smul₀ ne, zero_sub, neg_inj] at eq
    exact eq

end Toda.Riesz
