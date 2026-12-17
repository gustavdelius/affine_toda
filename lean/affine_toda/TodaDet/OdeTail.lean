module

public import TodaDet.OdeMoment
public import TodaFluctuation.FoldDecay

/-! Reversing the exponent introduces a bounded factor on any left
half-line. The opposite moment has zero boundary value at minus infinity. -/
@[expose] public section
noncomputable section
namespace Toda.OdeDet
open Complex Filter Set MeasureTheory Topology

variable {k : ℝ} {u v f : ℝ → ℂ} {l r : ℂ}

theorem flip (k : ℝ) (x : ℝ) :
    Folded.R (2*k) x * exp (-(k:ℂ)*x) = exp ((k:ℂ)*x) := by
  rw [Folded.R,← exp_add,ofReal_mul,ofReal_ofNat]
  congr 1
  ring

theorem reverse_int (hk : 0 < k) (hf : Integrable (scale k f)) (x : ℝ) :
    IntegrableOn (scale (-k) f) (Iic x) := by
  have h : Integrable (scale k f) (volume.restrict (Iic x)) := hf.integrableOn
  have c : Continuous (Folded.R (2*k)) := by unfold Folded.R; fun_prop
  have b : ∀ᵐ y ∂volume.restrict (Iic x), ‖Folded.R (2*k) y‖ ≤ Real.exp (2*k*x) := by
    filter_upwards [ae_restrict_mem measurableSet_Iic] with y hy
    rw [Folded.R,← ofReal_mul,← ofReal_exp,Complex.norm_real,
      Real.norm_of_nonneg (Real.exp_pos _).le]
    exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left hy (by positivity))
  apply (h.bdd_mul c.aestronglyMeasurable b).congr
  filter_upwards with y
  rw [scale,scale,← mul_assoc,flip,ofReal_neg,neg_neg]

theorem reverse_lim (hk : 0 < k) (du : ∀ x, HasDerivAt u (v x) x)
    (dv : ∀ x, HasDerivAt v ((k:ℂ)^2*u x + f x) x)
    (hf : Integrable (scale k f)) (hu : Tendsto (scale k u) atBot (𝓝 l)) :
    Tendsto (moment (-k) u v) atBot (𝓝 0) := by
  have d := (moment_lim (Or.inl rfl) du dv hf hu).sub (hu.const_mul (2*(k:ℂ)))
  have t := (Folded.R_left (show 0 < 2*k by positivity)).mul d
  rw [zero_mul] at t
  apply t.congr'
  filter_upwards with y
  simp only [moment,scale,ofReal_neg,neg_neg]
  rw [mul_sub,← mul_assoc,flip]
  rw [show Folded.R (2*k) y * (2 * (k:ℂ) * (exp (-(k:ℂ)*y)*u y)) =
    2 * (k:ℂ) * ((Folded.R (2*k) y * exp (-(k:ℂ)*y))*u y) by ring,flip]
  ring

theorem reverse_eval (hk : 0 < k) (du : ∀ x, HasDerivAt u (v x) x)
    (dv : ∀ x, HasDerivAt v ((k:ℂ)^2*u x + f x) x)
    (hf : Integrable (scale k f)) (hu : Tendsto (scale k u) atBot (𝓝 l)) (x : ℝ) :
    (∫ y in Iic x, scale (-k) f y) = moment (-k) u v x := by
  have g : ∀ x, HasDerivAt v ((↑(-k):ℂ)^2*u x + f x) x := by
    simpa only [ofReal_neg,neg_sq] using dv
  simpa only [sub_zero] using integral_Iic_of_hasDerivAt_of_tendsto'
    (fun y _ => moment_deriv du g y) (reverse_int hk hf x) (reverse_lim hk du dv hf hu)

end Toda.OdeDet
