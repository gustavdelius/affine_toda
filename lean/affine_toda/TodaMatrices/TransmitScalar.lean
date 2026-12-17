module

public import TodaMatrices.TransmitPhase

/-! Pointwise reduction of the scalar bootstrap and crossing conditions.
These deductions are independent of any infinite product realization. -/
@[expose] public section
noncomputable section
namespace Toda.Transmit
open Complex
open scoped Real

theorem scalar_normalization {V W : Matrix Site Site ℂ} {a b c : ℂ}
    (h : V*W = c • (1 : Matrix Site Site ℂ)) (e : a*b*c = 1) :
    (a • V) * (b • W) = 1 := by
  rw [Matrix.smul_mul, Matrix.mul_smul, h, smul_smul, smul_smul, e, one_smul]

/-- The two scalar crossing equations one crossing apart. -/
theorem eliminate_bar {g g₂ bar C D : ℂ}
    (hI : g₂ * bar * C = 1) (hII : bar * g * D = 1) :
    g₂ / g = D / C := by
  have hg : g ≠ 0 := by intro h; simp [h] at hII
  have hc : C ≠ 0 := by intro h; simp [h] at hI
  rw [div_eq_div_iff hg hc]
  linear_combination g * D * hI - g₂ * C * hII

theorem shift_up (ω : ℝ) (θ θd : ℂ) {q : ℂ} (hq : q = -exp (-I*π*ω)) :
    spectral ω (θ + I*π) θd = (-q)⁻¹ * spectral ω θ θd := by
  have e := spectral_shift ω (θ+I*π) θd hq
  rw [add_sub_cancel_right] at e
  have hn : -q ≠ 0 := by rw [hq, neg_neg]; exact exp_ne_zero _
  rw [e, inv_mul_cancel_left₀ hn]

/-- Corrigan–Zambon shift equation (6.8) at rank two, derived from
both scalar crossing equations with the physical shift of X. -/
theorem scalar_recurrence (ω : ℝ) (θ θd : ℂ) {q : ℂ} (hq : q = -exp (-I*π*ω))
    (g bar : ℂ → ℂ)
    (hI : g (θ+2*I*π)*bar (θ+I*π)*cI q (spectral ω (θ+2*I*π) θd) = 1)
    (hII : bar (θ+I*π)*g θ*cII q (spectral ω (θ+I*π) θd) = 1) :
    g (θ+2*I*π)/g θ = (1+(-q⁻¹)^2*(spectral ω θ θd)^3) /
      (1+(-q⁻¹)^4*(spectral ω θ θd)^3) := by
  have hn : q ≠ 0 := by rw [hq]; exact neg_ne_zero.mpr (exp_ne_zero _)
  rw [eliminate_bar hI hII, show θ+2*I*π = θ+I*π+I*π by ring,
    shift_up ω (θ+I*π) θd hq, shift_up ω θ θd hq, cI, cII]
  congr 1 <;> field_simp
  ring

end Toda.Transmit
