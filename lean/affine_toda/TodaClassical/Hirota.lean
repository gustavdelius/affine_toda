module

public import TodaClassical.Spectrum
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Analysis.Complex.RealDeriv

@[expose] public section

/-! A moving one-soliton tau function. No division by tau is involved. -/
open Matrix
open scoped Real
noncomputable section
namespace Toda.Classical

open ZMod AddChar Complex
variable {h : ℕ} [NeZero h]

/-- Half the second bilinear derivative on a repeated function. -/
def bilinear (f : ℝ → ℂ) (u : ℝ) := f u * deriv (deriv f) u - (deriv f u)^2

private theorem exponential (A L C : ℂ) (u : ℝ) :
    bilinear (fun r : ℝ => 1 + A * exp (L*r + C)) u = L^2 * (A*exp (L*u+C)) := by
  have h (v : ℝ) : HasDerivAt (fun r : ℝ => A*exp (L*r+C)) (A*exp (L*v+C)*L) v := by
    simpa only [ofReal_one, mul_one, mul_assoc] using
      (((((hasDerivAt_id' v).ofReal_comp).const_mul L).add_const C).cexp.const_mul A)
  have e : deriv (fun r : ℝ => 1 + A*exp (L*r+C)) =
      fun r : ℝ => A*exp (L*r+C)*L := funext fun v => ((h v).const_add 1).deriv
  unfold bilinear
  rw [e, ((h u).mul_const L).deriv]
  ring

def pulse (a : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :=
  exp ((particleMass m a : ℂ) * ((x:ℂ)*cosh θ - (t:ℂ)*sinh θ) + ξ)

def tau (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :=
  1 + wave a j * pulse a m θ ξ x t

theorem time_space (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    bilinear (fun y => tau a j m θ ξ y t) x -
    bilinear (fun s => tau a j m θ ξ x s) t =
    (particleMass m a : ℂ)^2 * (wave a j * pulse a m θ ξ x t) := by
  let M : ℂ := particleMass m a
  have e (y s : ℝ) : pulse a m θ ξ y s =
      exp (M*cosh θ*y + (ξ - M*sinh θ*s)) := by
    unfold pulse M
    ring_nf
  have f (y s : ℝ) : pulse a m θ ξ y s =
      exp (-(M*sinh θ)*s + (ξ + M*cosh θ*y)) := by
    unfold pulse M
    ring_nf
  have ex : (fun y => tau a j m θ ξ y t) =
      fun y : ℝ => 1 + wave a j * exp (M*cosh θ*y + (ξ - M*sinh θ*t)) := by
    funext y; rw [tau, e]
  have et : (fun s => tau a j m θ ξ x s) =
      fun s : ℝ => 1 + wave a j * exp (-(M*sinh θ)*s + (ξ + M*cosh θ*x)) := by
    funext s; rw [tau, f]
  rw [ex, et, exponential, exponential, ← e, ← f, ← sub_mul, neg_sq,
    mul_pow, mul_pow M, ← mul_sub, cosh_sq_sub_sinh_sq, mul_one]

theorem neighbours (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    tau a j m θ ξ x t ^ 2 - tau a (j-1) m θ ξ x t * tau a (j+1) m θ ξ x t =
      (2 - stdAddChar a - (stdAddChar a)⁻¹) * (wave a j * pulse a m θ ξ x t) := by
  simp only [tau, wave, sub_eq_add_neg, mul_add, mul_one, mul_neg,
    map_add_eq_mul, map_neg_eq_inv]
  have hcancel := mul_inv_cancel₀ (phase_ne a)
  linear_combination -(stdAddChar (a*j) * pulse a m θ ξ x t)^2 * hcancel

/-- eq-hirota-bilinear for eq-an-soliton, including the double edge at h=2.
The sign of time matches the exponential exp(m_a (x cosh θ − t sinh θ) + ξ). -/
theorem moving_soliton (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    bilinear (fun y => tau a j m θ ξ y t) x -
    bilinear (fun s => tau a j m θ ξ x s) t =
    (m:ℂ)^2 * (tau a j m θ ξ x t ^ 2 - tau a (j-1) m θ ξ x t * tau a (j+1) m θ ξ x t) := by
  rw [time_space, neighbours, ← mul_assoc ((m:ℂ)^2), dispersion]

end Toda.Classical
