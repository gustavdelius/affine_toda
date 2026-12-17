module

public import TodaDet.OdeGreen

/-! Scalar Volterra equation and transmission moment from the
whole-line differential equation and the two end limits. -/
@[expose] public section
noncomputable section
namespace Toda.OdeDet
open Complex Filter Set MeasureTheory Topology

variable {k : ℝ} {u v f : ℝ → ℂ} {l r : ℂ}

theorem transmission (hk : 0 < k) (du : ∀ x, HasDerivAt u (v x) x)
    (dv : ∀ x, HasDerivAt v ((k:ℂ)^2*u x + f x) x)
    (hf : Integrable (scale k f)) (hl : Tendsto (scale k u) atBot (𝓝 l))
    (hr : Tendsto (scale k u) atTop (𝓝 r)) :
    l + (∫ y : ℝ, exp (-(k:ℂ)*y)/(2*(k:ℂ)) * f y) = r := by
  have e := integral_of_hasDerivAt_of_tendsto (moment_deriv du dv) hf
    (moment_lim (Or.inl rfl) du dv hf hl) (moment_lim (Or.inr rfl) du dv hf hr)
  have t : (fun y : ℝ => exp (-(k:ℂ)*y)/(2*(k:ℂ)) * f y) =
      fun y : ℝ => scale k f y / (2*(k:ℂ)) := by
    funext y
    rw [scale,div_mul_eq_mul_div₀]
  have n : (k:ℂ) ≠ 0 := ofReal_ne_zero.mpr hk.ne'
  rw [t,integral_div,e]
  field_simp
  ring

theorem formula (hk : 0 < k) (du : ∀ x, HasDerivAt u (v x) x)
    (dv : ∀ x, HasDerivAt v ((k:ℂ)^2 * u x + f x) x)
    (hf : Integrable (fun x : ℝ => exp (-(k:ℂ)*x) * f x))
    (hl : Tendsto (fun x : ℝ => exp (-(k:ℂ)*x)*u x) atBot (𝓝 l))
    (hr : Tendsto (fun x : ℝ => exp (-(k:ℂ)*x)*u x) atTop (𝓝 r)) :
    (∀ x : ℝ, u x + (∫ y : ℝ, (Pais.green (k:ℂ) x y -
      exp ((k:ℂ)*x) * (exp (-(k:ℂ)*y)/(2*(k:ℂ)))) * f y) = exp ((k:ℂ)*x) * l) ∧
    l + (∫ y : ℝ, exp (-(k:ℂ)*y)/(2*(k:ℂ)) * f y) = r :=
  ⟨volterra hk du dv hf hl,transmission hk du dv hf hl hr⟩

end Toda.OdeDet
