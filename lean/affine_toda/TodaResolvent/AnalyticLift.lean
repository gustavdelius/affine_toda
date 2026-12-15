module

public import TodaResolvent.AnalyticEstimates

/-! Differentiate the family in the L² norm. Point evaluation of L² classes
is avoided by using representative equalities for each increment separately. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Complex MeasureTheory Filter Topology Asymptotics
variable {μ : Measure ℝ} {f : ℝ → ℂ} {C r : ℝ} {z : ℂ}

def plane (f : ℝ → ℂ) (z : ℂ) (x : ℝ) := exp (z*x) * f x

def family (μ : Measure ℝ) (f : ℝ → ℂ) (z : ℂ) : Lp ℂ 2 μ := by
  classical
  exact if h : MemLp (plane f z) 2 μ then h.toLp _ else 0

theorem value (m : μ ≤ volume) (cf : Continuous f) (b : ∀ᵐ x ∂μ, ‖f x‖ ≤ C)
    (hr : 0 < r) (hz : ∀ᵐ x ∂μ, z.re*x ≤ -(r*|x|)) :
    ∀ᵐ x ∂μ, family μ f z x = plane f z x := by
  have c : Continuous (plane f z) := by unfold plane; fun_prop
  have h : MemLp (plane f z) 2 μ := by
    apply ((integrable hr).mono_measure m).of_le_mul (c := C) c.aestronglyMeasurable
    filter_upwards [b,hz] with x hb he
    rw [plane, norm_mul, modulate, mul_comm, majorant, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    exact mul_le_mul hb (Real.exp_le_exp.mpr he) (Real.exp_pos _).le ((norm_nonneg _).trans hb)
  rw [family, dite_eq_left h]
  exact h.coeFn_toLp

theorem slope_mem (m : μ ≤ volume) (cf : Continuous f) (b : ∀ᵐ x ∂μ, ‖f x‖ ≤ C)
    (hr : 0 < r) (hz : ∀ᵐ x ∂μ, z.re*x ≤ -(3*r*|x|)) :
    MemLp (fun x : ℝ => exp (z*x) * x * f x) 2 μ := by
  have c : Continuous (fun x : ℝ => exp (z*x) * x * f x) := by fun_prop
  apply ((integrable hr).mono_measure m).of_le_mul (c := C / r) c.aestronglyMeasurable
  filter_upwards [b,hz] with x hb he
  rw [norm_mul, norm_mul, modulate, norm_real, Real.norm_eq_abs, majorant, Real.norm_eq_abs,
    abs_of_pos (Real.exp_pos _)]
  have p : |x| ≤ Real.exp (r*|x|) / r := by
    rw [le_div_iff₀ hr, mul_comm]
    linarith [Real.add_one_le_exp (r*|x|)]
  have q : z.re*x + r*|x| ≤ -(r*|x|) := by nlinarith [abs_nonneg x]
  have cp := (norm_nonneg _).trans hb
  calc
    _ ≤ Real.exp (z.re*x) * (Real.exp (r*|x|) / r) * C := by gcongr
    _ = C / r * Real.exp (z.re*x + r*|x|) := by rw [Real.exp_add]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr q) (by positivity)

theorem differentiable (m : μ ≤ volume) (cf : Continuous f) (b : ∀ᵐ x ∂μ, ‖f x‖ ≤ C)
    (hr : 0 < r) (hz : ∀ᵐ x ∂μ, z.re*x ≤ -(3*r*|x|)) :
    DifferentiableAt ℂ (family μ f) z := by
  let F := family μ f
  let g := fun x : ℝ => exp (z*x) * x * f x
  let hg := slope_mem m cf b hr hz
  let G := hg.toLp g
  let d := (integrable hr).mono_measure m
  let D := d.toLp (majorant r)
  suffices HasDerivAt F G z from this.differentiableAt
  rw [hasDerivAt_iff_isLittleO_nhds_zero]
  refine (IsBigO.of_bound (C * (2/r^2) * ‖D‖) ?_).trans_isLittleO
    (isLittleO_pow_id (show (1:ℕ) < 2 by decide))
  filter_upwards [Metric.ball_mem_nhds (0 : ℂ) hr] with u hu
  rw [Metric.mem_ball, dist_zero_right] at hu
  have eq := value m cf b (show 0 < 3*r by positivity) hz
  have eq' : ∀ᵐ x ∂μ, F (z+u) x = plane f (z+u) x := by
    apply value m cf b hr
    filter_upwards [hz] with x he
    have hx : u.re*x ≤ r*|x| := (le_abs_self _).trans (by
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_right ((abs_re_le_norm u).trans hu.le) (abs_nonneg _))
    rw [add_re,add_mul]
    nlinarith [abs_nonneg x]
  change ‖F (z+u) - F z - u • G‖ ≤ C * (2/r^2) * ‖D‖ * ‖u^2‖
  rw [norm_pow, mul_right_comm (C * _) ‖D‖]
  apply Lp.norm_le_mul_norm_of_ae_le_mul
  filter_upwards [hz,b,eq,eq',hg.coeFn_toLp,d.coeFn_toLp,
    Lp.coeFn_sub (F (z+u)) (F z), Lp.coeFn_smul u G, Lp.coeFn_sub (F (z+u)-F z) (u • G)]
    with x he hb ev ev' slope dom hsub hmul hout
  change F z x = plane f z x at ev
  change G x = g x at slope
  change D x = majorant r x at dom
  simp only [hout,hsub,hmul,ev,ev',slope,dom,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,plane,g]
  refine (remainder hr he hu.le (f x)).trans ?_
  rw [majorant,Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
  gcongr

end Toda.HalfPlane
