module

public import TodaHeat.Levels

/-! The two linear factors have orders one at opposite points. Compute
the order as an integer before summing, including at a common root. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open Complex

def point (r : ℝ) : ℂ := -I * r

def line (r : ℝ) (z : ℂ) : ℂ := I*z-r

def jump (a : ℝ) (z : ℂ) : ℤ :=
  (if z = point a then 1 else 0) - (if z = point (-a) then 1 else 0)

theorem point_injective : Function.Injective point :=
  fun _ _ e => ofReal_injective (mul_left_cancel₀ (neg_ne_zero.mpr I_ne_zero) e)

theorem line_analytic (r : ℝ) (z : ℂ) : AnalyticAt ℂ (line r) z :=
  (analyticAt_const.mul analyticAt_id).sub analyticAt_const

theorem line_order (r : ℝ) (z : ℂ) :
    meromorphicOrderAt (line r) z = ↑(if z = point r then (1:ℤ) else 0) := by
  have e : line r = I • (fun k : ℂ => k - point r) := by
    funext k
    simp only [line,point,Pi.smul_apply,smul_eq_mul,mul_sub,← mul_assoc,mul_neg,I_mul_I]
    ring
  by_cases h : z = point r
  · subst z
    rw [ite_eq_left rfl,e,meromorphicOrderAt_const_smul_eq_meromorphicOrderAt I_ne_zero,
      meromorphicOrderAt_id_sub_const,WithTop.coe_one]
  have n : line r z ≠ 0 := by
    rw [e,Pi.smul_apply,smul_eq_mul]
    exact mul_ne_zero I_ne_zero (sub_ne_zero.mpr h)
  have p := line_analytic r z
  rw [ite_eq_right h,p.meromorphicOrderAt_eq,p.analyticOrderAt_eq_zero.mpr n]
  simp

theorem quotient_order (a : ℝ) (z : ℂ) :
    meromorphicOrderAt (line a / line (-a)) z = ↑(jump a z) := by
  rw [meromorphicOrderAt_div (line_analytic _ _).meromorphicAt
    (line_analytic _ _).meromorphicAt,line_order,line_order,jump,
    WithTop.LinearOrderedAddCommGroup.coe_sub]

theorem jump_neg (a : ℝ) (z : ℂ) : jump a (-z) = -jump a z := by
  have e (r : ℝ) : -z = point r ↔ z = point (-r) := by
    rw [neg_eq_iff_eq_neg,point,point,ofReal_neg,mul_neg]
  simp only [jump,e,neg_neg,neg_sub]

theorem jump_at (a r : ℝ) :
    jump a (point r) = (if r = a then 1 else 0) - (if r = -a then 1 else 0) := by
  simp only [jump,point_injective.eq_iff]

end Toda.Phase
