import ShiftCov
open Filter Topology Real Toda.NN Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R] {L X : ℝ}

theorem point_bound (x : Fin (W+1)) (q : Field R) (j : Index W R) :
    |pointShift x q j| ≤ |q j.2| / √(coord j.1) := by
  have hw : 0 < width W := by unfold width; positivity
  have hp : 0 < rate j.1 := eta_pos (gap_pos _)
  have he : coord j.1 ≤ width W * sinh (rate j.1) := by
    rw [mul_comm]
    exact (div_le_iff₀ hw).mp ((bounds _).1.trans (self_le_sinh_iff.mpr hp.le))
  rw [point_value,abs_div,abs_mul,abs_of_nonneg (sqrt_nonneg _)]
  exact div_le_div₀ (abs_nonneg _) (mul_le_of_le_one_left (abs_nonneg _) (abs_sin_le_one _))
    (sqrt_pos.mpr (coord_pos _)) (sqrt_le_sqrt he)

def pointCoord (m : Mesh 1 L) (x : Fin (m.W+1)) (q : Field R) (j : ℕ) (z : R) :=
  if h : j < m.W+1 then pointShift x q (⟨j,h⟩,z) else 0

theorem point_formula (m : Mesh 1 L) (x : Fin (m.W+1)) (q : Field R) (j : ℕ)
    (z : R) (hj : j < m.W+1) :
    pointCoord m x q j z = sin (frequency L j * (coord x * m.a)) * q z /
      √(L * (sinh (dispersion (frequency L j) m.a) / m.a)) := by
  rw [pointCoord,dite_eq_left hj,point_value]
  have he (s : ℝ) : L*(s / m.a) = width m.W * s := by
    rw [← mul_div_assoc,div_eq_iff m.pos.ne',mul_right_comm (width m.W)]
    exact congrArg (fun v => v * s) m.space.symm
  rw [he,rate_eq m,mode_value m ⟨j,hj⟩ x]

namespace Schedule
variable (b : Schedule L)

theorem point_limit (x : ∀ i, Fin (b.w i+1)) (q : Field R) (j : ℕ) (z : R)
    (hx : Tendsto (fun i => coord (x i) * dt (b.t i)) atTop (𝓝 X)) :
    Tendsto (fun i => pointCoord ((b.rows Unit).m i) (x i) q j z) atTop
      (𝓝 (sin (frequency L j * X) * q z / √(L * frequency L j))) := by
  have ha : Tendsto (fun i => dt (b.t i)) atTop (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨(b.rows Unit).small,Eventually.of_forall fun i => dt_pos _⟩
  have hw : 0 < L * frequency L j := by have := b.length; unfold frequency; positivity
  have hu := (Real.continuous_sin.tendsto _).comp (hx.const_mul (frequency L j))
  have hd := (((dispersion_limits (frequency L j)).2.comp ha).const_mul L).sqrt
  refine ((hu.mul_const (q z)).div hd (sqrt_pos.mpr hw).ne').congr' ?_
  filter_upwards [b.wide j] with i hi
  exact (point_formula ((b.rows Unit).m i) (x i) q j z (Nat.lt_succ_of_le hi)).symm

end Schedule
end Toda.Cylinder.Sine
