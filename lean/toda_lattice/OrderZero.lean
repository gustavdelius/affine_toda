import FreeTestLimit
import OrderCriterion
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {W : ℕ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L) (g : GasData J R 0)

theorem order_zero {t : ℝ} (ht : 0 < t) (u v : Field (Index W R)) :
    Tendsto (fun i => halfTerm ((b.rows R).probe g t (test v) (test u) i) 0)
      atTop (𝓝 (freeElement L t u v:ℂ)) := by
  refine (b.test_limit (sample_time b.grow ht) u v).congr' (Eventually.of_forall fun i => ?_)
  have he := lifted_power ((b.rows R).left i) (reference ((b.rows R).m i) R)
    (show 0 < sample (b.rows R).T t i from Nat.succ_pos _)
  simp only [halfTerm,Nat.factorial_zero,Nat.cast_one,inv_one,pow_zero,one_smul,
    iteratedDeriv_zero,Refinement.probe,disc_zero]
  exact congrArg (fun A : H R →L[ℂ] H R => inner ℂ (test u) (A (test v))) he

def PositiveOrders : Prop :=
  ∀ᶠ n in atTop, ∀ W, ∀ (u v : Field (Index W R)), ∀ l : ℕ, 0 < l →
    ∃ c, Tendsto (fun i => halfTerm ((b.rows R).probe g (dt n) (test v) (test u) i) l)
      atTop (𝓝 c)

theorem all_orders (h : b.PositiveOrders g) : b.OrderLimits g := by
  filter_upwards [h] with n hn W V u v l
  rw [← test_widen (le_max_left W V) u,← test_widen (le_max_right W V) v]
  cases l with
  | zero => exact ⟨_,b.order_zero g (dt_pos n) _ _⟩
  | succ l => exact hn _ _ _ _ (Nat.succ_pos _)

end Toda.Cylinder.Sine.Schedule
