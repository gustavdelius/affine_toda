import GainIntegral

open Real Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {D γ : ℝ} {N : ℕ}

def capCost (D γ : ℝ) := ENNReal.ofReal ((max 1 D)^γ)

theorem scale_single (hD : 0 < D) (hg : 0 ≤ γ) (r : ℝ) (hr : 0 < r) :
    ENNReal.ofReal ((D/r)^γ) ≤ capCost D γ *
      ((↑(N+1:ℕ) : ℝ≥0∞)^(γ/2)) * ENNReal.ofReal (exp (γ/2 * gain D (N+1) r)) := by
  have hh : 0 ≤ γ/2 := by positivity
  have he := Real.rpow_le_rpow (sq_nonneg _) (gain_scale D r (Nat.succ_pos N)) hh
  have ht (x : ℝ) (hx : 0 < x) : (x^2)^(γ/2) = x^γ := by
    rw [← Real.rpow_natCast_mul hx.le, Nat.cast_ofNat,show (2:ℝ)*(γ/2)=γ by ring]
  rw [ht _ (by positivity), Real.mul_rpow (by positivity) (by positivity),
    Real.mul_rpow (by positivity) (by positivity),ht _ (by positivity),
    Real.rpow_def_of_pos (exp_pos _),log_exp,mul_comm (gain _ _ _)] at he
  refine (ENNReal.ofReal_le_ofReal he).trans_eq ?_
  rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_mul (by positivity),
    ← ENNReal.ofReal_rpow_of_nonneg (by positivity) hh,ENNReal.ofReal_natCast]
  rfl

theorem scale_gain (hD : 0 < D) (hg : 0 ≤ γ) (r : Fin N → ℝ) (hr : ∀ i, 0 < r i) :
    (∏ i, ENNReal.ofReal ((D/r i)^γ)) ≤ capCost D γ ^ N *
      (((↑(N+1:ℕ) : ℝ≥0∞)^N)^(γ/2)) *
      ENNReal.ofReal (exp (γ/2 * ∑ i, gain D (N+1) (r i))) := by
  refine (prod_le_prod (fun i _ => scale_single (N := N) hD hg _ (hr i))).trans_eq ?_
  rw [prod_mul_distrib,prod_const,card_univ,Fintype.card_fin,mul_pow,
    ← ENNReal.rpow_mul_natCast,mul_comm _ (N:ℝ), ENNReal.rpow_natCast_mul,
    mul_sum,exp_sum,ENNReal.ofReal_prod_of_nonneg (fun _ _ => (exp_pos _).le)]

theorem factorial_growth (hg : 0 ≤ γ) (N : ℕ) :
    ((↑(N+1:ℕ) : ℝ≥0∞)^N)^(γ/2) ≤ (growth γ ^ 2)^N * (N.factorial:ℝ≥0∞)^(γ/2) := by
  cases N with
  | zero => simp
  | succ n =>
    refine (factorial_scale hg _).trans (mul_le_mul_left ?_ _)
    rw [← pow_mul]
    have hh : 1 ≤ growth γ := by
      have h1 : 1 ≤ ENNReal.ofReal (exp 1) := by
        rw [← ENNReal.ofReal_one]; exact ENNReal.ofReal_le_ofReal (Real.one_le_exp (by norm_num))
      simpa only [growth,ENNReal.one_rpow] using ENNReal.rpow_le_rpow h1 (by positivity : 0 ≤ γ/2)
    exact pow_le_pow_right₀ hh (by omega)

end Toda.NN
