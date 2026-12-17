module

public import TodaFluctuation.FoldFactor
public import Mathlib.Analysis.Complex.SqrtDeriv

/-! The last channel in the regular two-soliton background. The profile
is given before summing against simple roots and the cyclic wave. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open ComplexOrder

def R (μ x : ℝ) := Complex.exp ((μ:ℂ)*x)
def tau (c d : ℂ) (μ x : ℝ) := 1 + c*R μ x + d*(R μ x)^2
def head (c d : ℂ) (μ x : ℝ) := R μ x / tau c d μ x
def tangent (c d : ℂ) (μ x : ℝ) :=
  ((x:ℂ) * head c d μ x + c/(2*(μ:ℂ)) * (R μ x ^ 2 / tau c d μ x)) * (-(2*(μ:ℂ))⁻¹)

def profile (c d : ℂ) (μ x : ℝ) (κ : ℂ) :=
  Complex.exp (κ*x) * (1 + c*R μ x*factor μ κ + d*R μ x ^ 2 * factor μ κ ^ 2) /
    tau c d μ x

theorem rescale {M : ℂ} (h : M ≠ 0) (s κ : ℂ) : factor (s / M) (κ / M) = factor s κ := by
  simp only [factor, ← sub_div, ← add_div, div_div_div_cancel_right₀ h]

theorem profile_at (c d : ℂ) (μ x : ℝ) : profile c d μ x μ = head c d μ x := by
  simp [profile, head, R, factor]

/-- The derivative of each single factor in the dimensionful variable κ
at μ is 1/(2μ). The quadratic term has zero derivative. -/
theorem profile_deriv {μ : ℝ} (hm : 0 < μ) (c d : ℂ) (x : ℝ) :
    HasDerivAt (profile c d μ x)
      ((x:ℂ) * head c d μ x + c/(2*(μ:ℂ)) * (R μ x ^ 2 / tau c d μ x)) (μ:ℂ) := by
  have h := factor_deriv (Complex.ofReal_ne_zero.mpr hm.ne')
  have h₁ := (h.const_mul (c * R μ x)).const_add 1
  have h₂ := (h.pow 2).const_mul (d * R μ x ^ 2)
  have h₃ := ((hasDerivAt_id' (μ:ℂ)).mul_const (x:ℂ)).cexp
  refine ((h₃.mul (h₁.add h₂)).div_const (tau c d μ x)).congr_deriv ?_
  simp [factor, head, R]
  ring

def kappa (M z : ℂ) := Complex.sqrt (M^2-z)

theorem kappa_at {μ : ℝ} (hm : 0 < μ) (M : ℂ) : kappa M (M^2-(μ:ℂ)^2) = μ := by
  rw [kappa, sub_sub_cancel, ← Complex.ofReal_pow, Complex.sqrt_of_nonneg
    (Complex.zero_le_real.mpr (sq_nonneg _)), Complex.ofReal_re, Real.sqrt_sq hm.le]

theorem kappa_deriv {μ : ℝ} (hm : 0 < μ) (M : ℂ) :
    HasDerivAt (kappa M) (-(2*(μ:ℂ))⁻¹) (M^2-(μ:ℂ)^2) := by
  have h : (μ:ℂ)^2 ∈ Complex.slitPlane := by
    rw [← Complex.ofReal_pow, Complex.ofReal_mem_slitPlane]
    positivity
  have e := kappa_at hm M
  rw [kappa, sub_sub_cancel] at e
  refine ((Complex.hasDerivAt_sqrt h).comp_of_eq (M^2-(μ:ℂ)^2)
    ((hasDerivAt_id' _).const_sub (M^2)) (sub_sub_cancel _ _).symm).congr_deriv ?_
  rw [neg_div, Complex.cpow_neg, one_div, ← Complex.sqrt, e]
  ring

theorem lambda_deriv {μ : ℝ} (hm : 0 < μ) (c d M : ℂ) (x : ℝ) :
    HasDerivAt (fun z => profile c d μ x (kappa M z)) (tangent c d μ x)
      (M^2-(μ:ℂ)^2) :=
  (profile_deriv hm c d x).comp_of_eq _ (kappa_deriv hm M) (kappa_at hm M).symm

end Toda.Folded
