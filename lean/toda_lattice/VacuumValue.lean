import EndLimit
import WickDensity
open Toda.OS Real Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L t : ℝ} {l : ℕ}
open scoped RealInnerProductSpace
variable {R : Type} [Fintype R] [DecidableEq R] {W : ℕ}
namespace Schedule
variable (b : Schedule L)

def vacuumValue (k : ℕ → ℕ) (u v : Field (Index W R)) (i : ℕ) :=
  ‖reference ((b.rows R).m i) R‖ ^ k i *
    exp (∑ j : Index W R, b.transport k j.1.val i * v j * u j)

theorem vacuumValue_eq (k : ℕ → ℕ) (u v : Field (Index W R)) (i : ℕ) (h : W ≤ b.w i) :
    b.vacuumValue k u v i =
      vacuumTerm ((b.rows R).m i) (fill (widen h R) u) (fill (widen h R) v) (k i) := by
  apply congrArg (fun y : ℝ => ‖reference ((b.rows R).m i) R‖ ^ k i * exp y)
  change (∑ j : Index W R, b.transport k j.1.val i * v j * u j) =
    ⟪fill (widen h R) u,propagate (k i) (fill (widen h R) v)⟫
  rw [fill_dot]
  refine Finset.sum_congr rfl fun j _ => ?_
  change _ = r (widen h R j) ^ k i * pad (widen h R) v.ofLp (widen h R j) * u j
  rw [pad_on]
  exact congrArg (fun a => a * v j * u j) (b.transport_eq k i (widen h R j).1)

theorem vacuumValue_limit {k : ℕ → ℕ}
    (hk : Tendsto (fun i => (k i:ℝ)*dt (b.t i)) atTop (𝓝 t)) (u v : Field (Index W R)) :
    Tendsto (b.vacuumValue k u v) atTop (𝓝 (freeElement L t u v)) := by
  unfold vacuumValue freeElement
  apply (b.norm_limit R hk).mul
  apply Tendsto.rexp
  apply tendsto_finsetSum
  intro j _
  exact ((b.transport_limit hk _).mul_const _).mul_const _

end Schedule
end Toda.Cylinder.Sine
