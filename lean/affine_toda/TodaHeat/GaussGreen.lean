module

public import TodaHeat.GaussGreenBase

/-! The exact convolution computes the overlap of Green columns.
It also proves norm continuity and a uniform L² bound. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter MeasureTheory Set Complex
open scoped ComplexConjugate
variable {k : ℝ}

theorem ordered {w : ℂ} (hw : 0 < w.re) {x y : ℝ} (h : x ≤ y) :
    (∫ t : ℝ, Pais.green w x t * Pais.green w t y) =
      (1 + w * ↑|x-y|) * exp (-w * ↑|x-y|) / (4 * w^3) := by
  have i := green_integrable hw x y
  have n : w ≠ 0 := by intro e; simp [e] at hw
  rw [← intervalIntegral.integral_Iic_add_Ioi (b := x) i.integrableOn i.integrableOn,
    ← intervalIntegral.integral_interval_add_Ioi (a := x) (b := y) i.integrableOn i.integrableOn,
    left_tail hw h,right_tail hw h,between w h,abs_sub_comm x y,abs_of_nonneg (sub_nonneg.mpr h)]
  field_simp
  ring

theorem convolution (hk : 0 < k) (x y : ℝ) :
    (∫ t : ℝ, Pais.green k x t * Pais.green k t y) =
      (1 + (k:ℂ) * ↑|x-y|) * exp (-(k:ℂ) * ↑|x-y|) / (4 * (k:ℂ)^3) := by
  rcases le_total x y with h|h
  · exact ordered (w := k) hk h
  rw [abs_sub_comm x y,← ordered (w := k) hk h]
  apply integral_congr_ae
  filter_upwards with t
  rw [green_symm _ x t,green_symm _ t y,mul_comm]

def column (k x : ℝ) : FreeMode.H :=
  if hk : 0 < k then (green_mem (k := k) hk x).toLp _ else 0

theorem column_ae (hk : 0 < k) (x : ℝ) :
    ⇑(column k x) =ᵐ[volume] Pais.green k x := by
  rw [column,dite_eq_left hk]
  exact (green_mem (k := k) hk x).coeFn_toLp

theorem column_action (hk : 0 < k) (x : ℝ) (f : FreeMode.H) :
    inner ℂ (column k x) f = ∫ t, Pais.green k x t * f t := by
  rw [L2.inner_def]
  apply integral_congr_ae
  filter_upwards [column_ae hk x] with t e
  rw [RCLike.inner_apply',e,Pais.green,map_div₀,← exp_conj,map_mul,map_neg,
    conj_ofReal,conj_ofReal,map_mul,map_ofNat,conj_ofReal]

theorem pairing (hk : 0 < k) (x y : ℝ) :
    inner ℂ (column k x) (column k y) =
      (1 + (k:ℂ) * ↑|x-y|) * exp (-(k:ℂ) * ↑|x-y|) / (4 * (k:ℂ)^3) := by
  rw [column_action hk,← convolution hk]
  apply integral_congr_ae
  filter_upwards [column_ae hk y] with t e
  rw [e,green_symm _ y t]

theorem column_sq (hk : 0 < k) (x : ℝ) :
    ‖column k x‖ ^ 2 = (1 / (4 * (k:ℂ)^3)).re := by
  rw [← inner_self_eq_norm_sq (𝕜 := ℂ),pairing hk]
  simp

theorem column_cont (hk : 0 < k) : Continuous (column k) := by
  apply continuous_iff_continuousAt.mpr
  intro x
  apply tendsto_iff_dist_tendsto_zero.mpr
  have c : Continuous (fun y => dist (column k y) (column k x) ^ 2) := by
    simp_rw [dist_eq_norm,norm_sub_sq (𝕜 := ℂ),column_sq hk,pairing hk,
      RCLike.re_to_complex,div_eq_mul_inv]
    fun_prop
  simpa [Real.sqrt_sq dist_nonneg] using (c.tendsto x).sqrt

theorem column_bound (hk : 0 < k) : ∃ B : ℝ, ∀ x, ‖column k x‖ ≤ B := by
  refine ⟨‖column k 0‖,fun x => le_of_eq ?_⟩
  apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [column_sq hk,column_sq hk]

end Toda.Gauss
