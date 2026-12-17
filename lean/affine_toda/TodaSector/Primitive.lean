module

public import TodaSector.Base
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Tactic.Abel

/-! A primitive vanishing at the two infinite ends contributes zero
to the integral of its derivative around the half-strip. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
  {F D : ℂ → E} {a c : ℝ}

theorem primitive (hc : 0 < c)
    (d : ∀ z : ℂ, z.re ≤ a ∨ c ≤ |z.im| → HasDerivAt F (D z) z)
    (i : ∀ y : ℝ, c ≤ |y| → IntegrableOn (fun x : ℝ => D (x + y * I)) (Ioi a))
    (l : ∀ y : ℝ, c ≤ |y| → Tendsto (fun x : ℝ => F (x + y * I)) atTop (𝓝 0))
    (v : IntervalIntegrable (fun y : ℝ => D (a + y * I)) volume (-c) c) :
    contour D a c = 0 := by
  have r (y : ℝ) (hy : c ≤ |y|) : ray D a y = 0 - F (a + y * I) := by
    refine integral_Ioi_of_hasDerivAt_of_tendsto' ?_ (i y hy) (l y hy)
    intro x _
    have p := d (x + y * I) (Or.inr (by simpa using hy))
    have q := (hasDerivAt_id' x).ofReal_comp.add_const (y * I)
    simpa only [Function.comp_def,ofReal_one,one_smul] using p.scomp_of_eq x q rfl
  have u : vertical D a c = F (a + c * I) - F (a + (↑(-c) : ℂ) * I) := by
    rw [vertical,← intervalIntegral.integral_smul]
    refine intervalIntegral.integral_eq_sub_of_hasDerivAt
      (f := fun y : ℝ => F (a + y * I)) ?_ (v.smul I)
    intro y _
    have p := d (a + y * I) (Or.inl (by simp))
    have q := ((hasDerivAt_id' y).ofReal_comp.mul_const I).const_add (a : ℂ)
    simpa only [Function.comp_def,ofReal_one,one_mul] using p.scomp_of_eq y q rfl
  rw [contour,r (-c) (by rw [abs_neg,abs_of_pos hc]),r c (by rw [abs_of_pos hc]),u]
  abel

end Toda.Sector
