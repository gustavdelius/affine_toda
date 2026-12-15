module

public import TodaWell.Waves
public import TodaWell.WavesBound

/-! The scattering density differs from the free density by a multiple
of the normalized bound-state density. Its spatial integral matches the
phase-shift density, including the sign. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex MeasureTheory

def normalizedBound (a x : ℝ) := Real.sqrt (a/2) * bound a x
def excess (a k x : ℝ) := ‖jost a (I*k) x‖^2 - 1

variable {a : ℝ} (ha : 0 < a)
include ha

theorem normalized_sq (x : ℝ) : normalizedBound a x ^ 2 = bump a x / (2*a) := by
  rw [normalizedBound,mul_pow,Real.sq_sqrt (by positivity),bound,bump_eq]
  field_simp [(Real.cosh_pos (a*x)).ne']

theorem unit_mass :
    Integrable (fun x => normalizedBound a x ^ 2) ∧ (∫ x, normalizedBound a x ^ 2) = 1 := by
  simp_rw [normalized_sq ha]
  refine ⟨(bump_integrable ha).div_const _,?_⟩
  rw [integral_div,bump_mass ha,div_self (by positivity)]

theorem excess_eq (k x : ℝ) : excess a k x = -bump a x / (k^2+a^2) := by
  have p : ‖plane (I*k) x‖ = 1 := by simp [plane,norm_exp]
  have n : ‖I*k-(slope a x:ℂ)‖^2 = k^2+slope a x^2 := by
    rw [← normSq_eq_norm_sq]
    simp [normSq_apply]
    ring
  have d : ‖I*k+(a:ℂ)‖^2 = k^2+a^2 := by
    rw [← normSq_eq_norm_sq]
    simp [normSq_apply]
    ring
  rw [excess,jost,norm_div,norm_mul,p,one_mul,div_pow,n,d,bump]
  have e : 0 < k^2+a^2 := by positivity
  field_simp
  ring

theorem excess_mass (k : ℝ) :
    Integrable (excess a k) ∧ (∫ x, excess a k x) = -2*a/(k^2+a^2) := by
  rw [funext (excess_eq ha k)]
  refine ⟨(bump_integrable ha).neg.div_const _,?_⟩
  rw [integral_div,integral_neg,bump_mass ha,neg_mul]

theorem spatial_phase (M t : ℝ) {k : ℝ} (hk : 0 < k) :
    (↑(∫ x, excess a k x) : ℂ) * Real.exp (-t*(M^2+k^2)) / Real.pi =
      (Real.exp (-t*(M^2+k^2)) : ℂ) * logDeriv (Phase.well a) k / (Real.pi * I) := by
  rw [← Phase.log_density M a t hk,(excess_mass ha k).2,Phase.density]
  push_cast
  simp only [div_eq_mul_inv,mul_inv_rev]
  ring

end Toda.Well
