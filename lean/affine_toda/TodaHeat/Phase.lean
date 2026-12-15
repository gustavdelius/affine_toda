module

public import TodaHeat.PhaseBase
public import TodaHeat.GaussBase

/-! Real-axis density and the discrete contribution at one positive root. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open MeasureTheory Set Real Filter
variable {a t y : ℝ}

theorem density_eq (M a t k : ℝ) :
    density M a t k = exp (-t*(M^2-a^2)) * (-2*a/π) * weight a t k := by
  have e : exp (-t*(M^2+k^2)) = exp (-t*(M^2-a^2)) * exp (-(k^2+a^2)*t) := by
    rw [← exp_add]
    ring_nf
  rw [density,e,weight]
  simp only [div_eq_mul_inv,mul_inv_rev]
  ring

theorem integral_weight (ha : 0 < a) (ht : 0 ≤ t) :
    (∫ k in Ioi (0:ℝ), weight a t k) = π/(2*a) * (1 - Gauss.erf (a*√t)) := by
  rw [(marginal ha ht).2,Gauss.erfc]
  calc
    _ = (√π)^2/(2*a) * (1 - Gauss.erf (a*√t)) := by ring
    _ = _ := by rw [sq_sqrt pi_pos.le]

theorem evaluate (M : ℝ) (ha : 0 < a) (ht : 0 < t) :
    IntegrableOn (density M a t) (Ioi 0) ∧
    exp (-t*(M^2-a^2)) + (∫ k in Ioi (0:ℝ), density M a t k) = Gauss.term M a t := by
  have e : density M a t = fun k => exp (-t*(M^2-a^2)) * (-2*a/π) * weight a t k :=
    funext (density_eq M a t)
  rw [e,integral_const_mul,integral_weight ha ht.le,Gauss.term]
  refine ⟨(marginal ha ht.le).1.const_mul _,?_⟩
  have p := pi_pos
  field_simp
  ring

end Toda.Phase
