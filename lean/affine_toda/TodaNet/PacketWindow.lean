module

public import TodaNet.PacketStep
public import Mathlib.Analysis.Calculus.Deriv.Shift

/-! Subtract a phase-adjusted translate of the step. This leaves
a long plateau and two fixed-width transition regions. -/
@[expose] public section
noncomputable section
namespace Toda.Packet
open Complex Filter Topology MeasureTheory Set
open scoped ContDiff

def window (k R : ℝ) (f : ℝ → ℂ) (x : ℝ) := f x - phase k R * f (x-R)

theorem window_smooth (k R : ℝ) {f : ℝ → ℂ} (d : ContDiff ℝ ∞ f) :
    ContDiff ℝ ∞ (window k R f) :=
  d.sub (contDiff_const.mul (d.comp (contDiff_id.sub contDiff_const)))

theorem window_diff (k R : ℝ) {f : ℝ → ℂ} (d : Differentiable ℝ f) :
    deriv (window k R f) = window k R (deriv f) := by
  funext x
  have h : DifferentiableAt ℝ (fun t => f (t-R)) x :=
    d.differentiableAt.comp x (((hasDerivAt_id' x).differentiableAt).sub_const R)
  unfold window
  rw [deriv_fun_sub (d x) (h.const_mul (phase k R)),deriv_const_mul _ h,
    deriv_comp_sub_const]

theorem commutes (k R : ℝ) :
    residual k (window k R (step k)) = window k R (residual k (step k)) := by
  obtain ⟨d,t⟩ := contDiff_infty_iff_deriv.mp (step_smooth k)
  funext x
  rw [residual,window_diff k R d,window_diff k R (contDiff_infty_iff_deriv.mp t).1]
  simp only [window,residual]
  ring

theorem window_value (k R x : ℝ) :
    window k R (step k) x =
      phase k x * ((Real.smoothTransition x - Real.smoothTransition (x-R) : ℝ) : ℂ) := by
  have h : phase k R * phase k (x-R) = phase k x := by
    rw [phase,phase,phase,← exp_add,ofReal_sub]
    congr 1
    ring
  rw [window,step,step,← mul_assoc,h,ofReal_sub,mul_sub]

theorem window_norm (k R x : ℝ) : ‖window k R (step k) x‖ ≤ 1 := by
  rw [window_value,norm_mul,phase_norm,one_mul,norm_real,Real.norm_eq_abs,abs_le]
  constructor
  · linarith [Real.smoothTransition.nonneg x, Real.smoothTransition.le_one (x-R)]
  · linarith [Real.smoothTransition.le_one x, Real.smoothTransition.nonneg (x-R)]

theorem plateau (k R : ℝ) {x : ℝ} (hx : x ∈ Icc 1 R) :
    ‖window k R (step k) x‖ = 1 := by
  rw [window_value,Real.smoothTransition.one_of_one_le hx.1,
    Real.smoothTransition.zero_of_nonpos (sub_nonpos.mpr hx.2),sub_zero,
    ofReal_one,mul_one,phase_norm]

theorem window_compact (k : ℝ) {R : ℝ} (hr : 0 ≤ R) :
    HasCompactSupport (window k R (step k)) := by
  apply HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a := 0) (b := R+1))
  intro x hx
  by_contra h
  apply hx
  rw [window_value]
  rcases not_and_or.mp h with l|r
  · rw [Real.smoothTransition.zero_of_nonpos (lt_of_not_ge l).le,
      Real.smoothTransition.zero_of_nonpos (by linarith : x-R ≤ 0),sub_self,ofReal_zero,mul_zero]
  · rw [Real.smoothTransition.one_of_one_le (by linarith : 1 ≤ x),
      Real.smoothTransition.one_of_one_le (by linarith : 1 ≤ x-R),sub_self,ofReal_zero,mul_zero]

end Toda.Packet
