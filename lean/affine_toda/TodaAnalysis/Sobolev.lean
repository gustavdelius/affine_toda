module

public import Mathlib.MeasureTheory.Integral.IntegralEqImproper
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
public import Mathlib.MeasureTheory.Integral.Prod
public import Mathlib.MeasureTheory.Function.L2Space
public import Mathlib.Analysis.Calculus.Deriv.Support
public import Mathlib.Analysis.Calculus.Deriv.Shift
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.MeasureTheory.Group.Integral
public import Mathlib.Tactic.Linarith

/-! The one-dimensional H² domain criterion for classical representatives.
Use a unit-step Taylor remainder to control the missing first derivative.
All function-space conditions are with respect to Lebesgue measure. -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open MeasureTheory Set

variable {f g h : ℝ → ℂ}

/-- Weak derivative tested against compactly supported C¹ functions. -/
def Weak (f g : ℝ → ℂ) : Prop :=
  ∀ φ : ℝ → ℂ, HasCompactSupport φ → ContDiff ℝ 1 φ →
    (∫ x, f x * deriv φ x) = - ∫ x, g x * φ x

structure H2 (f g h : ℝ → ℂ) : Prop where
  zero : MemLp f 2 volume
  first : MemLp g 2 volume
  second : MemLp h 2 volume
  weak_first : Weak f g
  weak_second : Weak g h

theorem weak_deriv (df : ∀ x, HasDerivAt f (g x) x) (cg : Continuous g) :
    Weak f g := by
  intro φ hs hφ
  have cf : Continuous f := continuous_iff_continuousAt.mpr fun x => (df x).continuousAt
  have cd := hφ.continuous_deriv le_rfl
  apply integral_mul_deriv_eq_deriv_mul_of_integrable (fun x _ => df x)
    (fun x _ => (hφ.differentiable one_ne_zero x).hasDerivAt)
  · exact (cf.mul cd).integrable_of_hasCompactSupport hs.deriv.mul_left
  · exact (cg.mul hφ.continuous).integrable_of_hasCompactSupport hs.mul_left
  · exact (cf.mul hφ.continuous).integrable_of_hasCompactSupport hs.mul_left

theorem step_remainder (df : ∀ x, HasDerivAt f (g x) x)
    (dg : ∀ x, HasDerivAt g (h x) x) (ch : Continuous h) (x : ℝ) :
    (∫ t in Ioc (0 : ℝ) 1, (1-(t:ℂ)) * h (x+t)) = f (x+1) - (f x + g x) := by
  let F := fun t : ℝ => f (x+t) + (1-(t:ℂ)) * g (x+t)
  have d (t : ℝ) : HasDerivAt F ((1-(t:ℂ)) * h (x+t)) t := by
    have d₁ : HasDerivAt (fun t : ℝ => 1-(t:ℂ)) (-1) t := by
      simpa only [Complex.ofReal_one] using (hasDerivAt_id' t).ofReal_comp.const_sub (1:ℂ)
    have e := (df (x+t)).comp_const_add x t
    have k := (dg (x+t)).comp_const_add x t
    simpa only [neg_one_mul, add_neg_cancel_left] using! e.add (d₁.mul k)
  have c : Continuous (fun t : ℝ => (1-(t:ℂ)) * h (x+t)) := by fun_prop
  have e := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := (0:ℝ)) (b := 1)
    (fun t _ => d t) (c.intervalIntegrable _ _)
  rw [intervalIntegral.integral_of_le zero_le_one] at e
  simpa [F] using e

private theorem average_sq (r : ℝ → ℝ) (cr : Continuous r) :
    (∫ t in Ioc (0:ℝ) 1, r t)^2 ≤ ∫ t in Ioc (0:ℝ) 1, (r t)^2 := by
  let a := ∫ t in Ioc (0:ℝ) 1, r t
  have e : 0 ≤ ∫ t in Ioc (0:ℝ) 1, ((r t)^2 - (2*a) * r t) + a^2 := by
    apply integral_nonneg
    intro t
    change 0 ≤ r t ^ 2 - 2*a*r t + a^2
    nlinarith [sq_nonneg (r t - a)]
  have cs : Continuous (fun t => (r t)^2 - (2*a) * r t) := by fun_prop
  have c₂ : Continuous (fun t => r t ^ 2) := cr.pow 2
  have c₁ : Continuous (fun t => (2*a) * r t) := continuous_const.mul cr
  rw [integral_add cs.integrableOn_Ioc (continuous_const.integrableOn_Ioc),
    integral_sub c₂.integrableOn_Ioc c₁.integrableOn_Ioc,
    integral_const_mul, setIntegral_const, smul_eq_mul] at e
  have v : volume.real (Ioc (0:ℝ) 1) = 1 := by simp [Measure.real, Real.volume_Ioc]
  rw [v] at e
  unfold a at e
  linarith

theorem step_bound (df : ∀ x, HasDerivAt f (g x) x)
    (dg : ∀ x, HasDerivAt g (h x) x) (ch : Continuous h) (x : ℝ) :
    ‖f (x+1) - (f x + g x)‖^2 ≤ ∫ t in Ioc (0:ℝ) 1, ‖h (x+t)‖^2 := by
  rw [← step_remainder df dg ch]
  let r := fun t : ℝ => ‖h (x+t)‖
  have cr : Continuous r := by unfold r; fun_prop
  refine le_trans (pow_le_pow_left₀ (norm_nonneg _) ?_ 2) (average_sq r cr)
  refine norm_integral_le_integral_norm _ |>.trans ?_
  have c : Continuous (fun t : ℝ => ‖(1-(t:ℂ)) * h (x+t)‖) := by fun_prop
  apply integral_mono_ae c.integrableOn_Ioc cr.integrableOn_Ioc
  filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht
  have m : ‖1-(t:ℂ)‖ ≤ 1 := by
    rw [← Complex.ofReal_one, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs,
      abs_of_nonneg (sub_nonneg.mpr ht.2)]
    exact sub_le_self _ ht.1.le
  rw [norm_mul]
  exact mul_le_of_le_one_left (norm_nonneg _) m

theorem moving_integral (ch : Continuous h) (lh : MemLp h 2 volume) :
    Integrable (fun x : ℝ => ∫ t in Ioc (0:ℝ) 1, ‖h (x+t)‖^2) := by
  let K := fun p : ℝ × ℝ => ‖h (p.1+p.2)‖^2
  have ck : Continuous K := by unfold K; fun_prop
  have hk : Integrable K (volume.prod (volume.restrict (Ioc (0:ℝ) 1))) := by
    apply (integrable_prod_iff' ck.aestronglyMeasurable).mpr
    constructor
    · filter_upwards with t
      exact (lh.comp_measurePreserving (measurePreserving_add_right volume t)).norm.integrable_sq
    · have e (t : ℝ) : (∫ x, ‖K (x,t)‖) = ∫ x, ‖‖h x‖^2‖ :=
        integral_add_right_eq_self (fun x => ‖‖h x‖^2‖) t
      simp_rw [e]
      exact continuous_const.integrableOn_Ioc
  exact hk.integral_prod_left

theorem sobolev (df : ∀ x, HasDerivAt f (g x) x)
    (dg : ∀ x, HasDerivAt g (h x) x) (ch : Continuous h)
    (lf : MemLp f 2 volume) (lh : MemLp h 2 volume) : H2 f g h := by
  have cf : Continuous f := continuous_iff_continuousAt.mpr fun x => (df x).continuousAt
  have cg : Continuous g := continuous_iff_continuousAt.mpr fun x => (dg x).continuousAt
  refine ⟨lf, ?_, lh, weak_deriv df cg, weak_deriv dg ch⟩
  let r := fun x : ℝ => f (x+1) - (f x + g x)
  have cr : Continuous r := by unfold r; fun_prop
  have lr : MemLp r 2 volume := by
    apply (memLp_two_iff_integrable_sq_norm cr.aestronglyMeasurable).mpr
    apply (moving_integral ch lh).mono' (cr.norm.pow 2).aestronglyMeasurable
    filter_upwards with x
    rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
    exact step_bound df dg ch x
  have lt := lf.comp_measurePreserving (measurePreserving_add_right volume (1:ℝ))
  have eq : g = (f ∘ (· + (1:ℝ)) - f) - r := by
    funext x
    simp only [Pi.sub_apply, Function.comp_apply, r]
    abel
  rw [eq]
  exact (lt.sub lf).sub lr

end Toda.Domain
