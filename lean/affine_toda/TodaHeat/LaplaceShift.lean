module

public import TodaHeat.Laplace
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

/-! Two forward differences remove the quadratic small-time loss
in Fourier inversion. Their multiplier is nonzero on the open half-line. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set
open Toda.Laplace (ν)

def multiplier (t : ℝ) : ℂ := Complex.ofReal ((1 - Real.exp (-t))^2)
def weighted (F : ℝ → ℂ) (s t : ℝ) : ℂ := (Real.exp (-s*t) : ℂ) * F t

theorem shifted_integral {F : ℝ → ℂ} {s : ℝ}
    (i : Integrable (weighted F s) ν) (j : Integrable (weighted F (s+1)) ν)
    (k : Integrable (weighted F (s+2)) ν) :
    Integrable (weighted (fun t => multiplier t * F t) s) ν ∧
    (∫ t, weighted (fun t => multiplier t * F t) s t ∂ν) =
      (∫ t, weighted F s t ∂ν) - 2 * (∫ t, weighted F (s+1) t ∂ν) +
      (∫ t, weighted F (s+2) t ∂ν) := by
  have e : weighted (fun t => multiplier t * F t) s =
      fun t => weighted F s t - 2 * weighted F (s+1) t + weighted F (s+2) t := by
    funext t
    simp only [weighted,multiplier,show -(s+1)*t = -s*t + -t by ring,
      show -(s+2)*t = -s*t + -t + -t by ring,Real.exp_add,Complex.ofReal_mul,
      Complex.ofReal_pow,Complex.ofReal_sub,Complex.ofReal_one]
    ring
  rw [e]
  have m : Integrable (fun t => weighted F s t - 2 * weighted F (s+1) t) ν := i.sub (j.const_mul _)
  exact ⟨m.add k,by rw [integral_add m k,integral_sub i (j.const_mul 2),integral_const_mul]⟩

theorem shifted_bound {c s C t : ℝ} {F : ℝ → ℂ} (ht : 0 < t)
    (b : ‖((Real.exp (-c*t)*t^2 : ℝ) : ℂ) * F t‖ ≤ C) :
    ‖weighted (fun t => multiplier t * F t) s t‖ ≤ Real.exp ((c-s)*t) * C := by
  have p : 0 < 1 - Real.exp (-t) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (by linarith))
  have q : 1 - Real.exp (-t) ≤ t := by linarith [Real.add_one_le_exp (-t)]
  have e : Real.exp (-s*t) = Real.exp ((c-s)*t) * Real.exp (-c*t) := by
    rw [← Real.exp_add]
    congr 1
    ring
  refine le_trans ?_ (mul_le_mul_of_nonneg_left b (Real.exp_pos _).le)
  simp only [weighted,multiplier,norm_mul,Complex.norm_real,Real.norm_of_nonneg (Real.exp_pos _).le,
    Real.norm_of_nonneg (sq_nonneg _),Real.norm_of_nonneg (mul_nonneg (Real.exp_pos _).le (sq_nonneg _)),
    mul_assoc]
  rw [e,mul_assoc]
  gcongr

end Toda.Heat
