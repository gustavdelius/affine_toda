import HeatLogs
import ExactHeat
open Filter Topology Real Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ}

theorem log_share (m : Mesh 1 L) (R : Type) [Fintype R] [DecidableEq R] :
    log (freeShare m R) = Fintype.card R * ∑' j, termLog m j := by
  have hp (j : Index m.W R) : 1 - r j ^ (m.T+1) ≠ 0 :=
    (sub_pos.mpr (pow_lt_one₀ (decay_pos j.1).le (decay_lt j.1)
      (Nat.succ_ne_zero m.T))).ne'
  rw [exact_share,log_sum,Real.log_prod (fun j _ => hp j),
    Fintype.sum_prod_type,Finset.mul_sum]
  simp only [r,Finset.sum_const,Finset.card_univ,nsmul_eq_mul]

theorem scaled_norm (m : Mesh 1 L) (R : Type) [Fintype R] [DecidableEq R] (k : ℕ) :
    ‖reference m R‖^k = exp ((k*m.a) * (Fintype.card R * ∑' j, termLog m j)) := by
  have hp := (exp_pos _).trans_le (base_bounds m R).1
  rw [← log_share,← free_share_norm,log_pow,Nat.cast_succ,
    show k*m.a * (((m.T:ℝ)+1)*log ‖reference m R‖) =
      k*log ‖reference m R‖ by
        rw [← mul_assoc, mul_assoc (k:ℝ) m.a, mul_comm m.a,m.time,mul_one],
    exp_nat_mul,exp_log hp]

namespace Schedule
variable (b : Schedule L)

theorem share_limit (R : Type) [Fintype R] [DecidableEq R] :
    Tendsto (fun i => freeShare ((b.rows R).m i) R) atTop
      (𝓝 (exp (Fintype.card R * logProduct L))) := by
  refine ((b.logs_limit.const_mul (Fintype.card R:ℝ)).rexp).congr' (Eventually.of_forall fun i => ?_)
  exact (congrArg exp (log_share ((b.rows R).m i) R).symm).trans
    (exp_log ((exp_pos _).trans_le (share_bounds _ R).1))

theorem norm_limit (R : Type) [Fintype R] [DecidableEq R] {k : ℕ → ℕ} {t : ℝ}
    (ht : Tendsto (fun i => (k i:ℝ)*dt (b.t i)) atTop (𝓝 t)) :
    Tendsto (fun i => ‖reference ((b.rows R).m i) R‖^k i) atTop
      (𝓝 (exp (t * (Fintype.card R * logProduct L)))) := by
  exact ((ht.mul (b.logs_limit.const_mul (Fintype.card R:ℝ))).rexp).congr'
    (Eventually.of_forall fun i => (scaled_norm ((b.rows R).m i) R (k i)).symm)

end Schedule
end Toda.Cylinder.Sine
