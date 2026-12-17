module

public import TodaHeat.GaussGreenBase
public import TodaHeat.Levels

/-! Exact scalar Schur mass and its bound on a vertical line. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter MeasureTheory Set Complex
open Toda.Classical (particleMass)
variable {k : ℂ}

theorem kernel_mass (hk : 0 < k.re) :
    Schur.Mass (Pais.green k) (1/(‖k‖*k.re)) := by
  have n : 0 < ‖k‖ := hk.trans_le (re_le_norm _)
  have r (x : ℝ) : Integrable (fun t => ‖Pais.green k x t‖) ∧
      (∫ t, ‖Pais.green k x t‖) = 1/(‖k‖*k.re) := by
    have a := Schur.marginal hk x
    have b := Schur.flip (Schur.marginal hk (-x))
    have e : (fun t => ‖Pais.green k x t‖) =ᵐ[volume]
        fun t => (2*‖k‖)⁻¹ * (‖Feature.F k x t‖ + ‖Feature.F k (-x) (-t)‖) := by
      filter_upwards [show ∀ᵐ t : ℝ, t ≠ x from ae_iff.mpr (by simp)] with t h
      rw [Kernel11.sum_kernel _ _ _ h,norm_mul,norm_inv,norm_mul]
      rcases lt_or_gt_of_ne h with v|v
      · simp [Feature.F,v.le,not_le.mpr v]
      · simp [Feature.F,v.le,not_le.mpr v]
    refine ⟨((a.1.add b.1).const_mul _).congr e.symm,?_⟩
    rw [integral_congr_ae e,integral_const_mul,integral_add a.1 b.1,a.2,b.2]
    field_simp
    norm_num
  refine ⟨?_,Gauss.green_mem hk,by positivity,r,?_⟩
  · exact (show Continuous (fun p : ℝ × ℝ => Pais.green k p.1 p.2) from
      by unfold Pais.green; fun_prop).stronglyMeasurable
  · intro t
    simp_rw [fun x => Gauss.green_symm k x t]
    exact r t

theorem vertical_rate {h : ℕ} (m : ℝ) (b : ZMod h) {c : ℝ} (hc : 1 ≤ c) (y : ℝ) :
    let k := Regular.rate m b (-((c:ℂ)+2*Real.pi*I*y))
    0 < k.re ∧ 1/(‖k‖*k.re) ≤ 2/(c+|y|) := by
  intro k
  have cp : 0 < c := zero_lt_one.trans_le hc
  have p : 0 < k.re := by
    apply Physical.rate_pos
    apply mem_slitPlane_iff.mpr
    left
    rw [sub_neg_eq_add,← ofReal_pow,add_re,ofReal_re]
    simp
    positivity
  have e : k^2 = (particleMass m b : ℂ)^2 + ((c:ℂ)+2*Real.pi*I*y) := by
    have d := Regular.dispersion m b (-((c:ℂ)+2*Real.pi*I*y))
    unfold k
    linear_combination -d
  have a : k.re*k.re - k.im*k.im = (particleMass m b)^2 + c := by
    have t := congrArg Complex.re e
    rw [← ofReal_pow,sq k,add_re,ofReal_re] at t
    simpa using t
  have j : 2*k.re*k.im = 2*Real.pi*y := by
    have t := congrArg Complex.im e
    rw [← ofReal_pow,sq k,add_im,ofReal_im] at t
    simp at t
    linarith
  have l : |y| ≤ |2*k.re*k.im| := by
    rw [j,abs_mul,abs_of_pos (by positivity : 0 < 2*Real.pi)]
    exact le_mul_of_one_le_left (abs_nonneg _) (by linarith [Real.two_le_pi])
  have v : c + |y| ≤ 2*k.re*k.re := by
    rcases le_total 0 (2*k.re*k.im) with t|t
    · rw [abs_of_nonneg t] at l
      nlinarith [sq_nonneg (k.re-k.im),sq_nonneg (particleMass m b)]
    · rw [abs_of_nonpos t] at l
      nlinarith [sq_nonneg (k.re+k.im),sq_nonneg (particleMass m b)]
  have n : 0 < ‖k‖ := p.trans_le (re_le_norm _)
  refine ⟨p,(div_le_div_iff₀ (by positivity) (by positivity)).mpr ?_⟩
  rw [one_mul,← mul_assoc]
  exact v.trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (re_le_norm _) zero_le_two) p.le)

end Toda.Heat
