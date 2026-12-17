module

public import TodaDet.ProfileNuclearBounds
public import Mathlib.MeasureTheory.Integral.Prod

/-! A whole-line Schur estimate using equality of the two marginal masses. -/
@[expose] public section
noncomputable section
namespace Toda.Schur
open MeasureTheory Filter

abbrev H := Lp ℂ 2 (volume : Measure ℝ)

def action (K : ℝ → ℝ → ℂ) (f : H) (x : ℝ) := ∫ t, K x t * f t

def moment (K : ℝ → ℝ → ℂ) (f : H) (x t : ℝ) := ‖K x t‖ * ‖f t‖ ^ 2

structure Mass (K : ℝ → ℝ → ℂ) (B : ℝ) : Prop where
  c : StronglyMeasurable (Function.uncurry K)
  a : ∀ x, MemLp (K x) 2 volume
  p : 0 < B
  r : ∀ x, Integrable (fun t => ‖K x t‖) ∧ (∫ t, ‖K x t‖) = B
  s : ∀ t, Integrable (fun x => ‖K x t‖) ∧ (∫ x, ‖K x t‖) = B

variable {K : ℝ → ℝ → ℂ} {B : ℝ} (b : Mass K B)
include b

theorem row (f : H) (x : ℝ) : Integrable (fun t => K x t * f t) :=
  (b.a x).integrable_mul (Lp.memLp f)

theorem moment_int (f : H) :
    Integrable (Function.uncurry (moment K f)) (volume.prod volume) := by
  have sm : AEStronglyMeasurable (Function.uncurry (moment K f)) (volume.prod volume) :=
    b.c.norm.aestronglyMeasurable.mul
      ((Lp.aestronglyMeasurable f).norm.pow 2).aemeasurable.comp_snd.aestronglyMeasurable
  refine (integrable_prod_iff' sm).mpr ⟨Eventually.of_forall fun t => (b.s t).1.mul_const (‖f t‖ ^ 2),?_⟩
  refine ((Lp.memLp f).norm.integrable_sq.const_mul B).congr (Eventually.of_forall fun t => ?_)
  change B * ‖f t‖ ^ 2 = ∫ x, ‖‖K x t‖ * ‖f t‖ ^ 2‖
  simp_rw [Real.norm_of_nonneg (mul_nonneg (norm_nonneg _) (sq_nonneg _))]
  rw [integral_mul_const,(b.s t).2]

theorem weighted (f : H) (x : ℝ) (i : Integrable (moment K f x)) :
    ‖action K f x‖ ^ 2 ≤ B * ∫ t, moment K f x t := by
  let A := ∫ t, ‖K x t‖ * ‖f t‖
  have m : ‖action K f x‖ ≤ A := by
    simpa only [norm_mul,action,A] using norm_integral_le_integral_norm (fun t => K x t * f t)
  have j : Integrable (fun t => ‖K x t‖ * ‖f t‖) :=
    (b.a x).norm.integrable_mul (Lp.memLp f).norm
  have d := integral_mono (j.const_mul (2*A*B))
    (((b.r x).1.const_mul (A^2)).add (i.const_mul (B^2))) (fun t => by
      simp only [Pi.add_apply,moment]
      nlinarith only [mul_nonneg (norm_nonneg (K x t)) (sq_nonneg (A-B*‖f t‖))])
  simp only [Pi.add_apply] at d
  rw [integral_add ((b.r x).1.const_mul _) (i.const_mul _),
    integral_const_mul,integral_const_mul,integral_const_mul,(b.r x).2] at d
  refine (pow_le_pow_left₀ (norm_nonneg _) m 2).trans (le_of_mul_le_mul_left ?_ b.p)
  change 2*A*B * A ≤ A^2 * B + B^2 * (∫ t, moment K f x t) at d
  linarith only [d]

end Toda.Schur
