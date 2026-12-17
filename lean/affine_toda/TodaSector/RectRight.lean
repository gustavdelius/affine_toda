module

public import TodaSector.Base
public import Mathlib.Analysis.SpecialFunctions.Exp

/-! Both vertical pieces away from the spectrum vanish as their real
coordinate tends to positive infinity. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Complex Filter Set MeasureTheory
open scoped Topology Interval
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {F : ℂ → E} {a b c y : ℝ}

variable {t M : ℝ}

theorem end_limit (ht : 0 < t) (h : a ≤ b)
    (p : ∀ u : ℝ, u ∈ Ioc a b → c ≤ |u|)
    (d : ∀ z : ℂ, c ≤ |z.im| → ‖F z‖ ≤ Real.exp (-t*z.re) * M) :
    Tendsto (fun x : ℝ => I • ∫ u : ℝ in a..b, F (x + u * I)) atTop (𝓝 0) := by
  have g : Tendsto (fun x : ℝ => Real.exp (-t*x) * M * |b-a|) atTop (𝓝 0) := by
    simpa only [Function.comp_def,id_eq,zero_mul] using
      ((Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg
        (neg_neg_of_pos ht))).mul_const M).mul_const |b-a|
  refine squeeze_zero_norm (fun x => ?_) g
  rw [norm_smul,norm_I,one_mul]
  refine intervalIntegral.norm_integral_le_of_norm_le_const (fun u hu => ?_)
  rw [uIoc_of_le h] at hu
  simpa using d (x + u * I) (by simpa using p u hu)

theorem right_limit (ht : 0 < t) (_hc : 0 < c)
    (d : ∀ z : ℂ, c ≤ |z.im| → ‖F z‖ ≤ Real.exp (-t*z.re) * M) :
    ∀ u : ℝ, c ≤ u → Tendsto (fun x : ℝ =>
      (I • ∫ y : ℝ in c..u, F (x + y * I)) +
      (I • ∫ y : ℝ in -u..-c, F (x + y * I))) atTop (𝓝 0) := by
  intro u hu
  have p := end_limit ht hu (fun v hv => hv.1.le.trans (le_abs_self v)) d
  have q := end_limit ht (neg_le_neg hu) (c := c) (by
    intro v hv
    have h : c ≤ -v := by simpa only [neg_neg] using neg_le_neg hv.2
    exact h.trans (neg_le_abs v)) d
  simpa only [add_zero] using p.add q

end Toda.Sector
