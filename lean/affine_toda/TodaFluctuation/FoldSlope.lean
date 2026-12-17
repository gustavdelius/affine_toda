module

public import TodaFluctuation.FoldDecay

/-! Spatial derivatives at the threshold. Both slopes vanish, including
the slope of the generalized solution with a nonzero right limit. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Filter Topology

def upper (c d : ℂ) (μ x : ℝ) := R μ x ^ 2 / tau c d μ x
def rate (c d : ℂ) (μ x : ℝ) :=
  (μ:ℂ) * (1 - c * head c d μ x - 2*d * upper c d μ x)

variable {c d : ℂ} {μ : ℝ}

theorem R_deriv (μ x : ℝ) : HasDerivAt (R μ) (R μ x * μ) x := by
  simpa only [R, Complex.ofReal_one, mul_one] using!
    (((hasDerivAt_id' x).ofReal_comp.const_mul (μ:ℂ)).cexp)

theorem head_slope (reg : ∀ x, tau c d μ x ≠ 0) (x : ℝ) :
    HasDerivAt (head c d μ) (head c d μ x * rate c d μ x) x := by
  have h := R_deriv μ x
  have ht := ((h.const_mul c).const_add 1).add ((h.pow 2).const_mul d)
  refine (h.fun_div ht (reg x)).congr_deriv ?_
  unfold rate head upper tau
  simp only [Pi.add_apply, Pi.pow_apply]
  have hn := reg x
  unfold tau at hn
  generalize 1 + c * R μ x + d * R μ x ^ 2 = T at hn ⊢
  field_simp [hn]
  ring

theorem upper_slope (reg : ∀ x, tau c d μ x ≠ 0) (x : ℝ) :
    HasDerivAt (upper c d μ) (upper c d μ x * ((μ:ℂ) + rate c d μ x)) x := by
  have e : upper c d μ = fun t => R μ t * head c d μ t := by
    funext t
    rw [upper, head, ← mul_div_assoc, sq]
  rw [e]
  refine ((R_deriv μ x).mul (head_slope reg x)).congr_deriv ?_
  ring

theorem tangent_slope (reg : ∀ x, tau c d μ x ≠ 0) (x : ℝ) :
    HasDerivAt (tangent c d μ)
      ((head c d μ x + (x:ℂ) * head c d μ x * rate c d μ x +
        c/(2*(μ:ℂ)) * (upper c d μ x * ((μ:ℂ) + rate c d μ x))) * (-(2*(μ:ℂ))⁻¹)) x := by
  have h := (hasDerivAt_id' x).ofReal_comp.mul (head_slope reg x)
  refine ((h.add ((upper_slope reg x).const_mul (c/(2*(μ:ℂ))))).mul_const
    (-(2*(μ:ℂ))⁻¹)).congr_deriv ?_
  rw [Complex.ofReal_one]
  ring

private theorem decay {l : Filter ℝ} {u : ℂ} (reg : ∀ x, tau c d μ x ≠ 0)
    (h : Tendsto (head c d μ) l (𝓝 0))
    (hx : Tendsto (fun x : ℝ => (x:ℂ)*head c d μ x) l (𝓝 0))
    (hu : Tendsto (upper c d μ) l (𝓝 u)) (he : u * (1 - d*u) = 0) :
    Tendsto (deriv (head c d μ)) l (𝓝 0) ∧
    Tendsto (deriv (tangent c d μ)) l (𝓝 0) := by
  have hr : Tendsto (rate c d μ) l (𝓝 ((μ:ℂ) * (1 - 2*d*u))) := by
    unfold rate
    simpa only [mul_zero, sub_zero] using!
      (((h.const_mul c).const_sub 1).sub (hu.const_mul (2*d))).const_mul (μ:ℂ)
  constructor
  · rw [show deriv (head c d μ) = _ from funext fun t => (head_slope reg t).deriv]
    simpa only [zero_mul] using! h.mul hr
  rw [show deriv (tangent c d μ) = _ from funext fun t => (tangent_slope reg t).deriv]
  have e : u * ((μ:ℂ) + μ * (1 - 2*d*u)) = 0 := by
    linear_combination 2*(μ:ℂ)*he
  have hr' := (hu.mul (hr.const_add (μ:ℂ))).const_mul (c/(2*(μ:ℂ)))
  simpa only [zero_mul, zero_add, e, mul_zero] using!
    ((h.add (hx.mul hr)).add hr').mul_const (-(2*(μ:ℂ))⁻¹)

theorem slope_left (hm : 0 < μ) (reg : ∀ x, tau c d μ x ≠ 0) :
    Tendsto (deriv (head c d μ)) atBot (𝓝 0) ∧
    Tendsto (deriv (tangent c d μ)) atBot (𝓝 0) := by
  refine decay (u := 0) reg (head_left hm c d) ?_ ?_ (zero_mul _)
  · simp_rw [head, ← mul_div_assoc]
    simpa only [zero_div] using!
      (xR_left hm).div (tau_left hm c d) one_ne_zero
  · simpa using! ((R_left hm).pow 2).div (tau_left hm c d) one_ne_zero

theorem slope_right (hm : 0 < μ) (hd : d ≠ 0) (reg : ∀ x, tau c d μ x ≠ 0) :
    Tendsto (deriv (head c d μ)) atTop (𝓝 0) ∧
    Tendsto (deriv (tangent c d μ)) atTop (𝓝 0) := by
  refine decay (u := d⁻¹) reg (head_right hm c hd) ?_ ?_ (by simp [hd])
  · simp_rw [head_rev, ← mul_div_assoc]
    simpa only [zero_div] using! (xR_right hm).div (rev_right hm c d) hd
  · have e : upper c d μ = fun x => (rev c d μ x)⁻¹ := by
      funext x
      rw [upper, rev_eq, inv_div]
    rw [e]
    exact (rev_right hm c d).inv₀ hd

end Toda.Folded
