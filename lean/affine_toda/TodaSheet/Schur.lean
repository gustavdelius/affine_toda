module

public import TodaSheet.SchurOperator
public import TodaDet.OdeFeatureBase
public import Mathlib.MeasureTheory.Group.Integral

/-! The two half-line convolution operators on the whole real line. -/
@[expose] public section
noncomputable section
namespace Toda.Schur
open MeasureTheory Filter
open Toda.Feature (F)
open Complex Set
variable {k : ℂ}

theorem reflect (k : ℂ) (x t : ℝ) : F k (-x) (-t) = F k t x := by
  simp only [F,Set.indicator,mem_Iic,neg_le_neg_iff,neg_sub_neg]

theorem marginal (hk : 0 < k.re) (x : ℝ) :
    Integrable (fun t => ‖F k x t‖) ∧ (∫ t, ‖F k x t‖) = 1/k.re := by
  have v : (fun t => ‖F k x t‖) = (Iic x).indicator
      (fun t => Real.exp (-(k.re*x)) * Real.exp (k.re*t)) := by
    funext t
    by_cases p : t ∈ Iic x
    · rw [F,indicator_of_mem p,indicator_of_mem p,norm_exp,mul_re,neg_re,ofReal_re,ofReal_im,
        mul_zero,sub_zero,← Real.exp_add]
      congr 1
      ring
    · rw [F,indicator_of_notMem p,indicator_of_notMem p,norm_zero]
  rw [v]
  refine ⟨(integrable_indicator_iff measurableSet_Iic).mpr ((integrableOn_exp_mul_Iic hk x).const_mul _),?_⟩
  rw [integral_indicator measurableSet_Iic,integral_const_mul,integral_exp_mul_Iic hk,
    ← mul_div_assoc,← Real.exp_add,neg_add_cancel,Real.exp_zero]

theorem flip {g : ℝ → ℝ} {B : ℝ} (e : Integrable g ∧ (∫ t, g t) = B) :
    Integrable (fun t => g (-t)) ∧ (∫ t, g (-t)) = B :=
  ⟨e.1.comp_neg,(integral_neg_eq_self g volume).trans e.2⟩

theorem mass (hk : 0 < k.re) : Mass (F k) (1/k.re) := by
  refine ⟨?_,Feature.mem hk,one_div_pos.mpr hk,marginal hk,fun t => ?_⟩
  · let S := {p : ℝ × ℝ | p.2 ≤ p.1}
    have h : MeasurableSet S := measurableSet_le measurable_snd measurable_fst
    have e : Function.uncurry (F k) = S.indicator
        (fun p : ℝ × ℝ => exp (-k * ↑(p.1-p.2))) := by
      funext p
      simp [Function.uncurry,F,S,Set.indicator]
    rw [e]
    exact (show Continuous (fun p : ℝ × ℝ => exp (-k * ↑(p.1-p.2))) from
      by fun_prop).stronglyMeasurable.indicator h
  · simpa only [reflect] using flip (marginal hk (-t))

theorem forward (hk : 0 < k.re) :
    ∃ R : H →L[ℂ] H, ∀ f : H, R f =ᵐ[volume] fun x => ∫ t, F k x t * f t :=
  solve (mass hk)

theorem backward (hk : 0 < k.re) :
    ∃ R : H →L[ℂ] H, ∀ f : H, R f =ᵐ[volume] fun x => ∫ t, F k (-x) (-t) * f t := by
  have b := mass hk
  apply solve (K := fun x t => F k (-x) (-t)) (B := 1/k.re)
  exact ⟨b.c.comp_measurable (show Measurable (fun p : ℝ × ℝ => (-p.1,-p.2)) from by fun_prop),
    fun x => (Feature.mem hk (-x)).comp_measurePreserving
      (Measure.measurePreserving_neg (volume : Measure ℝ)),b.p,
    fun x => flip (b.r (-x)),fun t => flip (b.s (-t))⟩

end Toda.Schur
