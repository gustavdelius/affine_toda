module

public import TodaDet.OdeLimits

/-! The combination e^(-kx) (u' + ku) has an integrable derivative.
Its limits are determined by those of e^(-kx) u. -/
@[expose] public section
noncomputable section
namespace Toda.OdeDet
open Complex Filter Set MeasureTheory Topology

variable {k : ℝ} {u v f : ℝ → ℂ} {l r : ℂ}

def scale (k : ℝ) (u : ℝ → ℂ) (x : ℝ) := exp (-(k:ℂ)*x)*u x

def moment (k : ℝ) (u v : ℝ → ℂ) (x : ℝ) := exp (-(k:ℂ)*x)*(v x + k*u x)

theorem scale_deriv (k : ℝ) (du : ∀ x, HasDerivAt u (v x) x) (x : ℝ) :
    HasDerivAt (scale k u) (moment k u v x - 2*k*scale k u x) x := by
  refine ((Green.plane (-(k:ℂ)) x).mul (du x)).congr_deriv ?_
  unfold moment scale
  ring

theorem moment_deriv (du : ∀ x, HasDerivAt u (v x) x)
    (dv : ∀ x, HasDerivAt v ((k:ℂ)^2*u x + f x) x) (x : ℝ) :
    HasDerivAt (moment k u v) (scale k f x) x := by
  refine ((Green.plane (-(k:ℂ)) x).mul
    ((dv x).add ((du x).const_mul (k:ℂ)))).congr_deriv ?_
  simp only [scale,Pi.add_apply]
  ring

theorem moment_lim {L : Filter ℝ} [L.NeBot] (h : L = atBot ∨ L = atTop)
    (du : ∀ x, HasDerivAt u (v x) x) (dv : ∀ x, HasDerivAt v ((k:ℂ)^2*u x + f x) x)
    (hf : Integrable (scale k f)) (hu : Tendsto (scale k u) L (𝓝 l)) :
    Tendsto (moment k u v) L (𝓝 (2*k*l)) := by
  have t : Tendsto (moment k u v) L (𝓝 (limUnder L (moment k u v))) := by
    rcases h with rfl|rfl
    · exact tendsto_limUnder_of_hasDerivAt_of_integrableOn_Iic (a := 0)
        (fun x _ => moment_deriv du dv x) hf.integrableOn
    · exact tendsto_limUnder_of_hasDerivAt_of_integrableOn_Ioi (a := 0)
        (fun x _ => moment_deriv du dv x) hf.integrableOn
  have e := derivative_zero h (scale_deriv k du) hu (t.sub (hu.const_mul (2*(k:ℂ))))
  rwa [sub_eq_zero.mp e] at t

end Toda.OdeDet
