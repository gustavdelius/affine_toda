import EndpointBound
import FreeTestLimit
open Real Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L t : ℝ} {l : ℕ}
open scoped RealInnerProductSpace
variable {R : Type} [Fintype R] [DecidableEq R] {W : ℕ}
namespace Schedule
variable (b : Schedule L)

def transport (k : ℕ → ℕ) (j i : ℕ) :=
  exp (-((k i:ℝ) * dt (b.t i) * (dispersion (frequency L j) (dt (b.t i)) / dt (b.t i))))

theorem transport_eq (k : ℕ → ℕ) (i : ℕ) (j : Fin (b.w i+1)) :
    b.transport k j.val i = decay j ^ k i := by
  have ha := dt_pos (b.t i)
  have he : rate j = dispersion (frequency L j.val) (dt (b.t i)) :=
    rate_eq ((b.rows Unit).m i) j
  rw [transport,decay,he,← exp_nat_mul]
  congr 1
  field_simp

theorem transport_limit {k : ℕ → ℕ}
    (hk : Tendsto (fun i => (k i:ℝ)*dt (b.t i)) atTop (𝓝 t)) (j : ℕ) :
    Tendsto (b.transport k j) atTop (𝓝 (exp (-(t*frequency L j)))) :=
  (hk.mul (b.mode_limit j)).neg.rexp

def endValue (k : ℕ → ℕ) (u : Field (Index W R)) (x : ∀ i, Fin (b.w i+1)) (q : Field R)
    (i : ℕ) :=
  ∑ j : Index W R, b.transport k j.1.val i *
    pointCoord ((b.rows Unit).m i) (x i) q j.1.val j.2 * u j

theorem endValue_eq (k : ℕ → ℕ) (u : Field (Index W R)) (x : ∀ i, Fin (b.w i+1))
    (q : Field R) (i : ℕ) (h : W ≤ b.w i) :
    b.endValue k u x q i = ⟪fill (widen h R) u,propagate (k i) (pointShift (x i) q)⟫ := by
  rw [endValue,fill_dot]
  apply Finset.sum_congr rfl
  intro j _
  have hj : j.1.val < ((b.rows Unit).m i).W + 1 := Nat.lt_succ_of_le
    ((Nat.le_of_lt_succ j.1.isLt).trans h)
  have he : pointCoord ((b.rows Unit).m i) (x i) q j.1.val j.2 =
      pointShift (x i) q (widen h R j) := by
    unfold pointCoord
    rw [dite_eq_left hj]
    rfl
  rw [he]
  exact congrArg (fun a => a * pointShift (x i) q (widen h R j) * u j)
    (b.transport_eq k i (widen h R j).1)

def endLimit (L t : ℝ) (u : Field (Index W R)) (X : ℝ) (q : Field R) :=
  ∑ j : Index W R, exp (-(t*frequency L j.1.val)) *
    (sin (frequency L j.1.val * X) * q j.2 / √(L * frequency L j.1.val)) * u j

theorem endValue_limit {k : ℕ → ℕ} {X : ℝ}
    (hk : Tendsto (fun i => (k i:ℝ)*dt (b.t i)) atTop (𝓝 t))
    (u : Field (Index W R)) (x : ∀ i, Fin (b.w i+1)) (q : Field R)
    (hx : Tendsto (fun i => coord (x i) * dt (b.t i)) atTop (𝓝 X)) :
    Tendsto (b.endValue k u x q) atTop (𝓝 (endLimit L t u X q)) := by
  unfold endValue endLimit
  apply tendsto_finsetSum
  intro j _
  exact ((b.transport_limit hk _).mul (b.point_limit x q _ _ hx)).mul_const _

end Schedule
end Toda.Cylinder.Sine
