module

public import TodaHeat.LaplaceLocal
public import Mathlib.Analysis.Complex.Basic

/-! Uniqueness for continuous complex functions on the open half-line
using the Laplace transform at sufficiently large positive parameters. -/
@[expose] public section
noncomputable section
namespace Toda.Laplace
open Filter Topology MeasureTheory Set

theorem shifted (a : ℝ) (f : ℝ → ℂ)
    (h : ∀ s : ℝ, a ≤ s →
      IntegrableOn (fun t => (Real.exp (-s*t) : ℂ) * f t) (Ioi 0) ∧
      (∫ t in Ioi (0:ℝ), (Real.exp (-s*t) : ℂ) * f t) = 0)
    (L : ℂ →L[ℝ] ℝ) :
    Moments (fun t => L ((Real.exp (-a*t) : ℂ) * f t)) := by
  intro n
  obtain ⟨i,z⟩ := h (a+n) (le_add_of_nonneg_right (by positivity))
  have e : (fun t => Real.exp (-t)^n * L ((Real.exp (-a*t) : ℂ) * f t)) =
      fun t => L ((Real.exp (-(a+n)*t) : ℂ) * f t) := by
    funext t
    rw [show -(a+(n:ℝ))*t = n * (-t) + -a*t by ring,Real.exp_add,Real.exp_nat_mul,
      Complex.ofReal_mul,mul_assoc,← Complex.real_smul (x := Real.exp (-t)^n),map_smul,smul_eq_mul]
  rw [e]
  refine ⟨L.integrable_comp i,?_⟩
  rw [L.integral_comp_comm i,z,map_zero]

theorem unique {f g : ℝ → ℂ} (cf : ContinuousOn f (Ioi 0)) (cg : ContinuousOn g (Ioi 0))
    (h : ∀ᶠ s : ℝ in atTop,
      IntegrableOn (fun t => (Real.exp (-s*t) : ℂ) * f t) (Ioi 0) ∧
      IntegrableOn (fun t => (Real.exp (-s*t) : ℂ) * g t) (Ioi 0) ∧
      (∫ t in Ioi (0:ℝ), (Real.exp (-s*t) : ℂ) * f t) =
        ∫ t in Ioi (0:ℝ), (Real.exp (-s*t) : ℂ) * g t) :
    EqOn f g (Ioi 0) := by
  obtain ⟨a,b⟩ := eventually_atTop.mp h
  intro x hx
  have e (L : ℂ →L[ℝ] ℝ) : L ((Real.exp (-a*x) : ℂ) * (f x - g x)) = 0 := by
    have d := shifted a (fun t => f t - g t) (by
      intro s hs
      obtain ⟨i,j,z⟩ := b s hs
      simp only [mul_sub]
      exact ⟨i.sub j,by rw [integral_sub i j,z,sub_self]⟩) L
    have c : Continuous (fun t : ℝ => (Real.exp (-a*t) : ℂ)) := by fun_prop
    exact d.zero (L.continuous.comp_continuousOn (c.continuousOn.mul (cf.sub cg))) hx
  have p : (Real.exp (-a*x) : ℂ) * (f x - g x) = 0 := Complex.ext (e Complex.reCLM) (e Complex.imCLM)
  exact sub_eq_zero.mp ((mul_eq_zero.mp p).resolve_left
    (Complex.ofReal_ne_zero.mpr (Real.exp_pos _).ne'))

end Toda.Laplace
