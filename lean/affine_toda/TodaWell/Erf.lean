module

public import TodaWell.Widths
public import TodaHeat.Phase

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Sector (weight)
variable {X : ℂ → ℂ} (D : Divisor X)

theorem real_pair (M : ℝ) (ha : 0 < a) (ht : 0 < t) :
    weight t (energy M a) -
      (∫ k : ℝ in Ioi 0, density a k * weight t ↑(wave M k)) = ↑(Gauss.term M a t) := by
  have e : (fun k => density a k * weight t ↑(wave M k)) =
      fun k => -(↑(Phase.density M a t k) : ℂ) := by
    funext k
    simp only [density,weight,wave,Phase.density,ofReal_div,ofReal_exp,ofReal_mul,ofReal_neg,
      ofReal_add,ofReal_pow,ofReal_ofNat]
    ring
  rw [e,integral_neg,integral_complex_ofReal,sub_neg_eq_add,← (Phase.evaluate M ha ht).2,
    ofReal_add,ofReal_exp,ofReal_mul,ofReal_neg,ofReal_sub,ofReal_pow,ofReal_pow]
  rfl

def sumErf (M t : ℝ) (D : Divisor X) :=
  ∑ w ∈ widths M D, (order M D w : ℝ) *
    Real.exp (-t*M^2*(1-w^2)) * Gauss.erf (M*w*Real.sqrt t)

theorem level_erf (hm : 0 < M) (h : BoundedRoots M X) (ht : 0 < t) :
    evaluated M t D = ↑(sumErf M t D) := by
  rw [evaluated,discrete,(continuum_sum D M ht).2,← sub_eq_add_neg,← Finset.sum_sub_distrib,
    sumErf,widths,Finset.sum_image (width_injective D hm h),ofReal_sum]
  refine Finset.sum_congr rfl fun b hb => ?_
  have p : 0 < M * (b.re / M) := mul_pos hm (div_pos (D.pos b hb) hm)
  have r := real_pair M p ht
  rw [recover D hm h hb] at r
  rw [← mul_sub,r,order,recover D hm h hb,mul_assoc,Gauss.term,
    show -t * M^2 * (1-(b.re/M)^2) = -t * (M^2-(M*(b.re/M))^2) by ring,
    ofReal_mul,ofReal_mul,ofReal_intCast,ofReal_mul]

def level (M : ℝ) (C : Family M) := divisor (level_hypotheses (channels C))

theorem contribution_erf (hm : 0 < M) (C : Family M) (ht : 0 < t) :
    contribution M t (channels C) = ↑(sumErf M t (level M C)) :=
  level_erf _ hm (bounded_level C) ht

end Toda.Well
