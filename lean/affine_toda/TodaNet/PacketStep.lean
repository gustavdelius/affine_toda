module

public import Mathlib.Analysis.SpecialFunctions.SmoothTransition
public import Mathlib.Analysis.Calculus.ContDiff.Deriv
public import Mathlib.Analysis.Calculus.Deriv.Support
public import Mathlib.MeasureTheory.Function.LpSpace.Indicator
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import TodaContinuum.GreenBeam

/-! Turn on a free plane wave over a fixed unit interval.
Its Helmholtz residual is supported in this interval. -/
@[expose] public section
noncomputable section
namespace Toda.Packet
open Complex Filter Topology MeasureTheory Set
open scoped ContDiff

def phase (k x : ℝ) := exp ((k * I) * (x:ℂ))
def step (k x : ℝ) := phase k x * (Real.smoothTransition x : ℂ)
def residual (k : ℝ) (f : ℝ → ℂ) (x : ℝ) := deriv (deriv f) x + (k:ℂ)^2 * f x

theorem phase_norm (k x : ℝ) : ‖phase k x‖ = 1 := by
  unfold phase
  rw [mul_right_comm,← ofReal_mul,norm_exp_ofReal_mul_I]

theorem step_smooth (k : ℝ) : ContDiff ℝ ∞ (step k) := by
  have e : ContDiff ℝ ∞ (phase k) := (contDiff_const.mul ofRealCLM.contDiff).cexp
  exact e.mul (ofRealCLM.contDiff.comp Real.smoothTransition.contDiff)

theorem phase_sol (k x : ℝ) : residual k (phase k) x = 0 := by
  have d (t : ℝ) : HasDerivAt (phase k) (phase k t * (k*I)) t := Green.plane _ _
  have e : deriv (phase k) = fun t => phase k t * (k*I) := funext fun t => (d t).deriv
  rw [residual,e,((d x).mul_const ((k:ℂ)*I)).deriv,mul_assoc,← sq,mul_pow,I_sq]
  ring

theorem residual_compact (k : ℝ) : HasCompactSupport (residual k (step k)) := by
  apply HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a := (0:ℝ)) (b := 1))
  intro x hx
  by_contra q
  apply hx
  rcases not_and_or.mp q with l|r
  · have h : step k =ᶠ[𝓝 x] (0 : ℝ → ℂ) := by
      filter_upwards [gt_mem_nhds (lt_of_not_ge l)] with y hy
      simp [step,Real.smoothTransition.zero_of_nonpos (le_of_lt hy)]
    rw [residual,h.deriv.deriv_eq,h.self_of_nhds]
    simp
  · have h : step k =ᶠ[𝓝 x] phase k := by
      filter_upwards [lt_mem_nhds (lt_of_not_ge r)] with y hy
      simp [step,Real.smoothTransition.one_of_one_le (le_of_lt hy)]
    rw [residual,h.deriv.deriv_eq,h.self_of_nhds]
    exact phase_sol _ _

theorem residual_mem (k : ℝ) : MemLp (residual k (step k)) 2 volume := by
  have d := (contDiff_infty_iff_deriv.mp (step_smooth k)).2
  have c := (contDiff_infty_iff_deriv.mp d).2.continuous
  have h : Continuous (residual k (step k)) :=
    c.add ((step_smooth k).continuous.const_mul _)
  exact h.memLp_of_hasCompactSupport (residual_compact k)

end Toda.Packet
