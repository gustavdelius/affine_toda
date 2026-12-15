module

public import TodaHeat.PhaseSigned
public import Mathlib.Analysis.Calculus.LogDeriv
public import Mathlib.Analysis.Complex.RealDeriv

/-! Momentum derivative of one reflectionless factor, with k real.
The phase density uses the sign fixed by k = -iκ. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set Real Filter
variable {a t y : ℝ}

open Complex (I)

def well (a k : ℝ) : ℂ := (I * k - a) / (I * k + a)

theorem log_well (a : ℝ) {k : ℝ} (hk : 0 < k) :
    logDeriv (well a) k = -2*I*a / (↑(k^2+a^2:ℝ) : ℂ) := by
  have n : I * k - (a:ℂ) ≠ 0 := by
    intro h
    exact hk.ne' (by simpa using congrArg Complex.im h)
  have d : I * k + (a:ℂ) ≠ 0 := by
    intro h
    exact hk.ne' (by simpa using congrArg Complex.im h)
  have e : HasDerivAt (fun x : ℝ => I * x) I k := by
    simpa using ((hasDerivAt_id' k).ofReal_comp.const_mul I)
  have p : (I * k - (a:ℂ)) * (I * k + (a:ℂ)) = -(↑(k^2+a^2:ℝ) : ℂ) := by
    rw [show (I*k-(a:ℂ))*(I*k+(a:ℂ)) = (I*k)^2-(a:ℂ)^2 by ring,mul_pow,Complex.I_sq]
    push_cast
    ring
  unfold well
  rw [logDeriv_fun_div (f := fun y : ℝ => I*y - (a:ℂ)) (g := fun y : ℝ => I*y + (a:ℂ))
      k n d (e.sub_const _).differentiableAt (e.add_const _).differentiableAt,
    logDeriv_apply,logDeriv_apply,(e.sub_const _).deriv,(e.add_const _).deriv,
    div_sub_div _ _ n d,p,div_neg]
  ring

theorem log_density (M a t : ℝ) {k : ℝ} (hk : 0 < k) :
    (density M a t k : ℂ) = (Real.exp (-t*(M^2+k^2)) : ℂ) * logDeriv (well a) k / (π * I) := by
  rw [density,log_well a hk,Complex.ofReal_div,Complex.ofReal_mul,Complex.ofReal_mul,
    Complex.ofReal_mul,Complex.ofReal_neg,Complex.ofReal_ofNat]
  have hi := Complex.I_ne_zero
  have b : (↑(k^2+a^2:ℝ):ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (by positivity)
  have hp : (↑π:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr pi_pos.ne'
  field_simp

end Toda.Phase
