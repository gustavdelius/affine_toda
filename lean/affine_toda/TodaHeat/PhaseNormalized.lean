module

public import TodaHeat.PhaseTrace

/-! Reparametrize the level in the book's variable w = i k / M. The
order in the error-function sum is the meromorphic order in w itself. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open Complex
variable {h : ℕ} [NeZero h] {m M w : ℝ} {a : ZMod h} {z : ℂ}

def normalized (m : ℝ) (a : ZMod h) (M : ℝ) := levelC m a M ∘ (fun z : ℂ => point M * z)

theorem point_ne (p : 0 < M) : point M ≠ 0 :=
  mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (ofReal_ne_zero.mpr p.ne')

theorem normalized_order (m : ℝ) (a : ZMod h) (z : ℂ) (p : 0 < M) :
    meromorphicOrderAt (normalized m a M) z = meromorphicOrderAt (levelC m a M) (point M*z) := by
  have c : AnalyticAt ℂ (fun u : ℂ => point M*u) z := analyticAt_const.mul analyticAt_id
  have d : deriv (fun u : ℂ => point M*u) z ≠ 0 := by
    rw [((hasDerivAt_id' z).const_mul (point M)).deriv,mul_one]
    exact point_ne p
  exact meromorphicOrderAt_comp_of_deriv_ne_zero c d

theorem normalized_real_order (m : ℝ) (a : ZMod h) (w : ℝ) (p : 0 < M) :
    meromorphicOrderAt (normalized m a M) (w:ℂ) = ↑(order m a M (point (M*w))) := by
  rw [normalized_order m a _ p,order_eq,point,point,ofReal_mul,mul_assoc]

theorem normalized_neg (m : ℝ) (a : ZMod h) (z : ℂ) (p : 0 < M) :
    meromorphicOrderAt (normalized m a M) (-z) = -meromorphicOrderAt (normalized m a M) z := by
  rw [normalized_order m a _ p,normalized_order m a _ p,mul_neg,order_eq,order_eq,order_neg,WithTop.LinearOrderedAddCommGroup.coe_neg]

theorem normalized_zero (m : ℝ) (a : ZMod h) (p : 0 < M) :
    meromorphicOrderAt (normalized m a M) 0 = 0 := by
  rw [normalized_order m a _ p,mul_zero,threshold]

theorem normalized_real (hm : 0 < m) (p : 0 < M) (hz : meromorphicOrderAt (normalized m a M) z ≠ 0) :
    ∃ r : ℝ, z = (r:ℂ) ∧ |r| ≤ 1 := by
  rw [normalized_order m a _ p] at hz
  obtain ⟨r,e,b,_⟩ := normalized_support hm hz
  refine ⟨r,mul_left_cancel₀ (point_ne p) ?_,b⟩
  rw [e,point,point,ofReal_mul,mul_assoc]

theorem normalized_widths (hm : 0 < m) (p : 0 < M) :
    w ∈ widths m a M ↔ 0 < w ∧ w ≤ 1 ∧ meromorphicOrderAt (normalized m a M) (w:ℂ) ≠ 0 := by
  rw [mem_widths hm,normalized_real_order m a w p,← WithTop.coe_zero,Ne,Ne,WithTop.coe_inj]

end Toda.Phase
