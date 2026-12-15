module

public import TodaWell.WavesBase

/-! The Jost solution at complex exponential rate r and the two scattering
asymptotics at r = ik, with the incident wave at minus infinity. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Filter Topology

def plane (r : ℂ) (x : ℝ) := exp (r*x)
def jost (a : ℝ) (r : ℂ) (x : ℝ) := plane r x * (r - slope a x) / (r+a)
def jostD (a : ℝ) (r : ℂ) (x : ℝ) := plane r x * (r * (r - slope a x) - bump a x) / (r+a)

theorem plane_deriv (r : ℂ) (x : ℝ) : HasDerivAt (plane r) (plane r x*r) x := by
  refine (((hasDerivAt_id' x).ofReal_comp.const_mul r).cexp).congr_deriv ?_
  simp [plane]

theorem jost_deriv (a : ℝ) (r : ℂ) (x : ℝ) : HasDerivAt (jost a r) (jostD a r x) x := by
  have d := (slope_deriv a x).ofReal_comp.const_sub r
  refine (((plane_deriv r x).mul d).div_const (r+a)).congr_deriv ?_
  unfold jostD
  ring

theorem jost_second (a : ℝ) (r : ℂ) (x : ℝ) :
    HasDerivAt (jostD a r) ((r^2 + potential a x) * jost a r x) x := by
  have d := ((slope_deriv a x).ofReal_comp.const_sub r).const_mul r
  have q := d.sub (bump_deriv a x).ofReal_comp
  refine (((plane_deriv r x).mul q).div_const (r+a)).congr_deriv ?_
  rw [potential_bump,jost,Pi.sub_apply]
  push_cast
  ring

theorem jost_equation (M a k x : ℝ) :
    -deriv (deriv (jost a (I*k))) x + ((M:ℂ)^2 + potential a x) * jost a (I*k) x =
      ((M:ℂ)^2 + (k:ℂ)^2) * jost a (I*k) x := by
  rw [show deriv (jost a (I*k)) = jostD a (I*k) from funext fun y => (jost_deriv a (I*k) y).deriv,
    (jost_second a (I*k) x).deriv,mul_pow,I_sq]
  ring

variable {a : ℝ} (ha : 0 < a)

theorem jost_ratio (a x : ℝ) (r : ℂ) :
    jost a r x / plane r x = (r - slope a x) / (r+a) := by
  rw [jost,div_right_comm,mul_div_cancel_left₀ _ (show plane r x ≠ 0 from exp_ne_zero _)]

include ha

theorem jost_left (k : ℝ) :
    Tendsto (fun x => jost a (I*k) x / plane (I*k) x) atBot (𝓝 1) := by
  have d : I*k+(a:ℂ) ≠ 0 := by
    intro e
    exact ha.ne' (by simpa using congrArg Complex.re e)
  simp only [jost_ratio]
  simpa only [ofReal_neg,sub_neg_eq_add,div_self d] using
    (((slope_left ha).ofReal.const_sub (I*k)).div_const (I*k+(a:ℂ)))

theorem jost_right (k : ℝ) :
    Tendsto (fun x => jost a (I*k) x / plane (I*k) x) atTop (𝓝 (Phase.well a k)) := by
  simp only [jost_ratio]
  exact ((slope_right ha).ofReal.const_sub (I*k)).div_const (I*k+(a:ℂ))

theorem reflectionless (M k : ℝ) :
    ∃ ψ : ℝ → ℂ, (∀ x, -deriv (deriv ψ) x + ((M:ℂ)^2 + potential a x)*ψ x =
        ((M:ℂ)^2 + (k:ℂ)^2)*ψ x) ∧
      Tendsto (fun x => ψ x / exp (I*k*x)) atBot (𝓝 1) ∧
      Tendsto (fun x => ψ x / exp (I*k*x)) atTop (𝓝 ((I*k-(a:ℂ))/(I*k+(a:ℂ)))) :=
  ⟨jost a (I*k),jost_equation M a k,jost_left ha k,jost_right ha k⟩

end Toda.Well
