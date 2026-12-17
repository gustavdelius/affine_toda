module

public import TodaDet.OdeFeatureBase

/-! The exact overlap formula gives both norm continuity and a
Hilbert space factorization of the free Green kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Feature
open Complex Filter MeasureTheory
open scoped ComplexConjugate

variable {k : ℂ}

theorem norm_squared (hk : 0 < k.re) (x : ℝ) :
    ‖vec k hk x‖ ^ 2 = (1 / (conj k + k)).re := by
  rw [← inner_self_eq_norm_sq (𝕜 := ℂ),pairing,min_self,
    show -conj k * x - k * x + (conj k + k) * x = 0 by ring,exp_zero]
  rfl

theorem norm_eq (hk : 0 < k.re) (x : ℝ) : ‖vec k hk x‖ = ‖vec k hk 0‖ := by
  apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [norm_squared,norm_squared]

theorem continuous_vec (hk : 0 < k.re) : Continuous (vec k hk) := by
  apply continuous_iff_continuousAt.mpr
  intro x
  apply tendsto_iff_dist_tendsto_zero.mpr
  have c : Continuous (fun y => dist (vec k hk y) (vec k hk x) ^ 2) := by
    simp_rw [dist_eq_norm,norm_sub_sq (𝕜 := ℂ),norm_squared,pairing,
      RCLike.re_to_complex,div_eq_mul_inv]
    fun_prop
  simpa [Real.sqrt_sq dist_nonneg] using (c.tendsto x).sqrt

theorem green (hk : 0 < k.re) (x y : ℝ) :
    inner ℂ (vec (conj k) hk x) (vec k hk y) = Pais.green k x y := by
  rw [pairing,starRingEnd_self_apply,Pais.green,← two_mul]
  congr 2
  rcases le_total x y with h|h
  · rw [min_eq_left h,abs_of_nonpos (sub_nonpos.mpr h),ofReal_neg,ofReal_sub]
    ring
  · rw [min_eq_right h,abs_of_nonneg (sub_nonneg.mpr h),ofReal_sub]
    ring

end Toda.Feature
