module

public import TodaSheet.Weak

/-! The one-sided Green integrals solve the two first-order equations.
Use signed antiderivatives, so the forcing has the same sign at either end. -/
@[expose] public section
noncomputable section
namespace Toda.Kernel11
open Filter Topology MeasureTheory Set Complex Toda.Domain
variable {k : ℂ} {u v f g : ℝ → ℂ}

def left (k : ℂ) (f : ℝ → ℂ) (x : ℝ) := ∫ t, Feature.F k x t * f t
def right (k : ℂ) (f : ℝ → ℂ) (x : ℝ) := -(∫ t : ℝ, Feature.F k (-x) (-t) * f t)

theorem reflected (hk : 0 < k.re) (x : ℝ) :
    MemLp (fun t : ℝ => Feature.F k (-x) (-t)) 2 volume :=
  (Feature.mem hk (-x)).comp_measurePreserving (Measure.measurePreserving_neg (volume : Measure ℝ))

theorem weak_left (hk : 0 < k.re) (hf : MemLp f 2 volume) :
    Weak (left k f) (fun x => -k * left k f x + f x) := by
  let G (t : ℝ) := exp (k*t) * f t
  have e (x : ℝ) : (fun t => Feature.F k x t * f t) =
      fun t => exp (-k*x) * (Iic x).indicator G t := by
    funext t
    by_cases h : t ∈ Iic x
    · simp only [Feature.F,indicator_of_mem h,G,← mul_assoc,← exp_add,ofReal_sub]
      ring_nf
    · simp [Feature.F,h]
  have ok (x) : IntegrableOn G (Iic x) := by
    have j : Integrable (fun t => Feature.F k x t * f t) := (Feature.mem hk x).integrable_mul hf
    rw [e] at j
    exact (integrable_indicator_iff measurableSet_Iic).mp
      ((integrable_const_mul_iff (isUnit_iff_ne_zero.mpr (exp_ne_zero _)) _).mp j)
  let U (x : ℝ) := ∫ t in Iic x, G t
  have l : left k f = fun x : ℝ => exp (-k*x) * U x := by
    funext x
    rw [left,e,integral_const_mul,integral_indicator measurableSet_Iic]
  rw [l]
  apply exp_primitive _ (hf.locallyIntegrable (by norm_num))
  intro x
  rw [neg_neg]
  exact intervalIntegral.integral_Iic_sub_Iic (ok 0) (ok x)

theorem weak_right (hk : 0 < k.re) (hf : MemLp f 2 volume) :
    Weak (right k f) (fun x => k * right k f x + f x) := by
  let G (t : ℝ) := exp (-k*t) * f t
  have e (x : ℝ) : (fun t : ℝ => Feature.F k (-x) (-t) * f t) =
      fun t => exp (k*x) * (Ici x).indicator G t := by
    funext t
    by_cases h : x ≤ t
    · simp only [Feature.F,indicator_of_mem (mem_Iic.mpr (neg_le_neg h)),
        indicator_of_mem (mem_Ici.mpr h),G,← mul_assoc,← exp_add,ofReal_sub,ofReal_neg]
      ring_nf
    · simp [Feature.F,h]
  have ok (x) : IntegrableOn G (Ioi x) := by
    have j : Integrable (fun t : ℝ => Feature.F k (-x) (-t) * f t) := (reflected hk x).integrable_mul hf
    rw [e] at j
    exact ((integrable_indicator_iff measurableSet_Ici).mp
      ((integrable_const_mul_iff (isUnit_iff_ne_zero.mpr (exp_ne_zero _)) _).mp j)).mono_set Ioi_subset_Ici_self
  let U (x : ℝ) := -(∫ t in Ioi x, G t)
  have l : right k f = fun x : ℝ => exp (k*x) * U x := by
    funext x
    rw [right,e,integral_const_mul,integral_indicator measurableSet_Ici,
      integral_Ici_eq_integral_Ioi,← mul_neg]
  rw [l]
  apply exp_primitive _ (hf.locallyIntegrable (by norm_num))
  intro x
  unfold U
  rw [neg_sub_neg]
  exact intervalIntegral.integral_Ioi_sub_Ioi' (ok 0) (ok x)

end Toda.Kernel11
