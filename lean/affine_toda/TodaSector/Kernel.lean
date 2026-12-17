module

public import TodaSector.Strip

/-! The heat weights for the first two powers of the resolvent. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

def weight (t : ℝ) (z : ℂ) := exp (-↑t * z)
def first (A : E →ₗ.[ℂ] E) (t : ℝ) (z : ℂ) := weight t z • R A z
def second (A : E →ₗ.[ℂ] E) (t : ℝ) (z : ℂ) := weight t z • (R A z * R A z)

theorem weight_norm (t : ℝ) (z : ℂ) : ‖weight t z‖ = Real.exp (-t*z.re) := by
  simp [weight,norm_exp]

theorem first_deriv (p : -z ∈ A.resolventSet) (t : ℝ) :
    HasDerivAt (first A t) (second A t z - (t:ℂ) • first A t z) z := by
  have q : HasDerivAt (weight t) ((-↑t) * weight t z) z := by
    unfold weight
    simpa only [mul_one,mul_comm] using ((hasDerivAt_id' z).const_mul (-(t:ℂ))).cexp
  have g := q.smul (deriv_R p)
  simp only [neg_mul,neg_smul,mul_smul,← sub_eq_add_neg] at g
  exact g

theorem second_diff (p : -z ∈ A.resolventSet) (t : ℝ) :
    DifferentiableAt ℂ (second A t) z := by
  have d := (deriv_R p).differentiableAt
  exact (show DifferentiableAt ℂ (weight t) z by unfold weight; fun_prop).smul (d.mul d)

variable (s : Strip A α v) (l : Left A) (ha : a < α) (hc : v < c) (ht : 0 < t)
include s l

theorem first_bound {r : ℝ} (hr : 0 < r) (hz : r ≤ α-z.re ∨ r ≤ |z.im|-v) :
    ‖first A t z‖ ≤ Real.exp (-t*z.re) * r⁻¹ := by
  rw [first,norm_smul,weight_norm]
  exact mul_le_mul_of_nonneg_left (bound s l hr hz) (Real.exp_pos _).le

theorem second_bound {r : ℝ} (hr : 0 < r) (hz : r ≤ α-z.re ∨ r ≤ |z.im|-v) :
    ‖second A t z‖ ≤ Real.exp (-t*z.re) * (r⁻¹)^2 := by
  rw [second,norm_smul,weight_norm,sq]
  have q := bound s l hr hz
  exact mul_le_mul_of_nonneg_left ((norm_mul_le _ _).trans
    (mul_self_le_mul_self (norm_nonneg _) q)) (Real.exp_pos _).le

end Toda.Sector
