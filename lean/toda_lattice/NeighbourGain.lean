import OrderScores

open Real Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

def gain (D : ℝ) (n : ℕ) (r : ℝ) :=
  log (max 1 ((min 1 D/r)^2/n))

variable {D r : ℝ} {n : ℕ}

theorem gain_nonneg (D : ℝ) (n : ℕ) (r : ℝ) : 0 ≤ gain D n r := log_nonneg (le_max_left _ _)

theorem gain_active (hD : 0 < D) (hn : 0 < n) (hr : 0 < r) (h : 0 < gain D n r) :
    r < D ∧ exp (gain D n r) ≤ (r^2)⁻¹ / n := by
  have he : 1 < (min 1 D/r)^2/n := by
    by_contra! he
    simp [gain,max_eq_left he] at h
  have hn' : (1:ℝ) ≤ n := by exact_mod_cast hn
  constructor
  · by_contra! h1
    have h2 := (div_le_one hr).mpr ((min_le_right 1 D).trans h1)
    have h3 : 0 ≤ min 1 D/r := by positivity
    rw [lt_div_iff₀ (by positivity)] at he
    nlinarith
  rw [gain, exp_log (by positivity),max_eq_right he.le,div_pow,← one_div (r^2)]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply div_le_div_of_nonneg_right _ (by positivity)
  nlinarith [min_le_left (1:ℝ) D,show 0 ≤ min 1 D by positivity]

theorem gain_scale (D r : ℝ) (hn : 0 < n) :
    (D/r)^2 ≤ (max 1 D)^2 * n * exp (gain D n r) := by
  rw [gain,exp_log (by positivity)]
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (le_max_right _ _) (by positivity))
  rw [← mul_div_assoc, mul_right_comm _ (n:ℝ),mul_div_cancel_right₀ _ (by positivity),
    ← mul_pow,← mul_div_assoc,show max 1 D * min 1 D = D by rcases le_total 1 D with h|h <;> simp [h]]

variable {X : Type} {d : X → X → ℝ}

theorem gain_scaled (hD : 0 < D) (hn : 0 < n) (hr : 0 < r) (h : 0 < gain D n r)
    (x y : X) (h0 : 0 ≤ d x y) (he : d x y ≤ r) :
    ENNReal.ofReal (exp (gain D n r)) ≤ scaled d n x y := by
  refine (ENNReal.ofReal_le_ofReal (gain_active hD hn hr h).2).trans ?_
  rw [scaled,kernel,ENNReal.ofReal_div_of_pos (by positivity), ENNReal.ofReal_natCast,
    ENNReal.ofReal_inv_of_pos (by positivity)]
  exact ENNReal.div_le_div_right (ENNReal.inv_le_inv.mpr
    (ENNReal.ofReal_le_ofReal (pow_le_pow_left₀ h0 he 2))) _

end Toda.NN
