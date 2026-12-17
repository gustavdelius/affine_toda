module

public import TodaFluctuation.JostDet

/-! Compute the denominator of the Jost quotient from the two free
plane-wave frames at an arbitrary spatial point. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Complex Toda.Wronskian

variable {ι C : Type*}

def plane (k : ℂ) (a : ι → ℂ) : Wave ι :=
  ⟨fun i x => exp (k*x)*a i, fun i x => k*exp (k*x)*a i⟩

theorem plane_deriv (k : ℂ) (a : ι → ℂ) (i : ι) (x : ℝ) :
    HasDerivAt ((plane k a).f i) ((plane k a).d i x) x := by
  have d : HasDerivAt (fun y : ℝ => k*y) k x := by
    simpa using (hasDerivAt_id' x).ofReal_comp.const_mul k
  refine (d.cexp.mul_const (a i)).congr_deriv ?_
  simp [plane, mul_comm]

variable [Fintype ι]

theorem plane_entry (k t : ℂ) (a b : ι → ℂ) (x : ℝ) :
    W (plane k a) (plane (-t) b) x = -(k+t) * exp ((k-t)*x) * ∑ i, a i*b i := by
  rw [W, Finset.mul_sum,sub_mul,exp_sub]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [plane,neg_mul,exp_neg,div_eq_mul_inv]
  ring

theorem plane_table [DecidableEq C] {bar : Equiv.Perm C} {e : C → ι → ℂ} {κ : C → ℂ}
    (h : Charge e bar) (hk : ∀ b, κ b = κ (bar b)) (x : ℝ) :
    table (fun b => plane (κ b) (e b)) (fun b => plane (-κ b) (e b)) x = free κ bar := by
  ext b c
  simp only [table,free,Matrix.of_apply,plane_entry,h b c]
  by_cases he : bar b = c
  · subst c
    rw [← hk b,sub_self,zero_mul,exp_zero,mul_one]
    ring
  · simp [he]

end Toda.Jost
