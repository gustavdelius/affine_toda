module

public import TodaChannel.Evaluate
public import TodaChannel.RationalAxis
public import Mathlib.MeasureTheory.Measure.Lebesgue.Integral

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

variable {X : ℂ → ℂ}

theorem half_line (h : RationalLevel X) (M : ℝ) (ht : 0 < t) :
    (∫ k : ℝ, weight t ↑(wave M k) * logDeriv X k) =
      2 * ∫ k : ℝ in Ioi 0, weight t ↑(wave M k) * logDeriv X k := by
  let f := fun k : ℝ => weight t ↑(wave M k) * logDeriv X k
  have e (k : ℝ) : f (-k) = f k := by
    simp only [f,wave,neg_sq,ofReal_neg,level_even h]
  have r : IntegrableOn f (Ioi 0) := (continuum_sum (divisor h) M ht).1
  have l : IntegrableOn f (Iic 0) := by
    rw [← Measure.map_neg_eq_self (volume : Measure ℝ)]
    let u : MeasurableEmbedding fun x : ℝ => -x := (Homeomorph.neg ℝ).measurableEmbedding
    rw [u.integrableOn_map_iff]
    simp only [Function.comp_def,e,neg_preimage,neg_Iic,neg_zero]
    exact Iff.mpr integrableOn_Ici_iff_integrableOn_Ioi r
  have p := integral_comp_neg_Iic 0 f
  simp only [e,neg_zero] at p
  change (∫ k, f k) = 2 * ∫ k in Ioi 0, f k
  have u := setIntegral_union (Iic_disjoint_Ioi le_rfl) measurableSet_Ioi l r
  rw [Iic_union_Ioi,Measure.restrict_univ] at u
  rw [u,p,two_mul]

theorem full_line_residues (h : RationalLevel X) (ha : enclosesLevel a c M (divisor h))
    (hc : 0 < c) (ht : 0 < t) :
    phaseIntegral (logDeriv (X ∘ momentum M)) a c t =
      discrete M t (divisor h) + (2 * Real.pi * I : ℂ)⁻¹ *
        ∫ k : ℝ, weight t ↑(wave M k) * logDeriv X k := by
  rw [single_level ha hc ht,evaluated,continuum,half_line h M ht]
  simp only [mul_inv_rev]
  ring

end Toda.Channel
