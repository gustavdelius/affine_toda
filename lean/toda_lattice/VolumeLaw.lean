import Density
import Sites
open MeasureTheory ProbabilityTheory Filter Matrix
open scoped ENNReal RealInnerProductSpace MatrixOrder NNReal
set_option autoImplicit false
noncomputable section
namespace Toda.Density

variable {D : Type} [Fintype D]
def bell (r : ℝ) := ENNReal.ofReal (Real.exp (-r/2))

theorem bell_prod {I : Type} [Fintype I] (x : I → ℝ) :
    ∏ i, bell (x i) = bell (∑ i, x i) := by
  classical
  suffices ∀ s : Finset I, ∏ i ∈ s, bell (x i) = bell (∑ i ∈ s, x i) from this _
  intro s
  induction s using Finset.induction_on with
  | empty => simp [bell]
  | @insert a s h ih =>
    rw [Finset.prod_insert h,Finset.sum_insert h,ih]
    simp only [bell,neg_add,add_div,Real.exp_add,ENNReal.ofReal_mul (Real.exp_pos _).le]

theorem standard_density (D : Type) [Fintype D] :
    ∃ c : ℝ≥0, 0 < c ∧ stdGaussian (Field D) =
      volume.withDensity (fun x : Field D => (c : ℝ≥0∞) * bell (‖x‖^2)) := by
  let b : ℝ≥0 := ⟨(Real.sqrt (2 * Real.pi))⁻¹,by positivity⟩
  have hb : 0 < b := by change (0:ℝ) < (Real.sqrt (2 * Real.pi))⁻¹; positivity
  refine ⟨b ^ Fintype.card D, by positivity, ?_⟩
  rw [← map_pi_eq_stdGaussian,pi_density D (measurable_gaussianPDF 0 1)
    (gaussianReal_of_var_ne_zero 0 one_ne_zero)]
  have hm := (PiLp.volume_preserving_toLp D).map_eq
  have hh := map_density (PiLp.volume_preserving_toLp D).measurable 1
    (hm.trans (one_smul ℝ≥0∞ _).symm)
    (f := fun x : D → ℝ => ∏ i, gaussianPDF 0 1 (x i))
    (g := fun x : Field D => (↑(b^Fintype.card D) : ℝ≥0∞) * bell (‖x‖^2))
    (by unfold bell; fun_prop) (by
      intro x
      have he (u : ℝ) : gaussianPDF 0 1 u = (b:ℝ≥0∞) * bell (u^2) := by
        simp only [gaussianPDF,gaussianPDFReal,NNReal.coe_one,mul_one,sub_zero,bell,
          ENNReal.ofReal_mul (show 0 ≤ (Real.sqrt (2 * Real.pi))⁻¹ by positivity)]
        rw [show ENNReal.ofReal (Real.sqrt (2 * Real.pi))⁻¹ = (b:ℝ≥0∞) by
          change ENNReal.ofReal (b:ℝ) = _; rw [ENNReal.ofReal_coe_nnreal]]
      simp_rw [he]
      rw [Finset.prod_mul_distrib,bell_prod,PiLp.norm_sq_eq_of_L2]
      simp [Real.norm_eq_abs])
  simpa only [one_mul] using! hh

variable [DecidableEq D] {C A : Matrix D D ℝ}

theorem root_change (hC : C.PosDef) (hi : A * C = 1) :
    ∃ e : Field D ≃L[ℝ] Field D,
      free C = (stdGaussian (Field D)).map e ∧ ∀ x, energy A (e x) = ‖x‖^2 := by
  let S := CFC.sqrt C
  have hss : S * S = C := CFC.sqrt_mul_sqrt_self C hC.posSemidef.nonneg
  have hs : IsUnit S := isUnit_of_mul_isUnit_left (y := S) (hss.symm ▸ hC.isUnit)
  have hi' : S * A * S = 1 := by
    apply hs.mul_right_cancel
    rw [mul_assoc,hss,mul_assoc,hi,mul_one,one_mul]
  let B := toEuclideanCLM (𝕜 := ℝ) S
  have hb : Function.Bijective B := ContinuousLinearMap.isUnit_iff_bijective.mp
    (hs.map (toEuclideanCLM (𝕜 := ℝ)))
  let e := ContinuousLinearEquiv.ofBijective B (LinearMap.ker_eq_bot.mpr hb.1)
    (LinearMap.range_eq_top.mpr hb.2)
  refine ⟨e,?_,fun x => ?_⟩
  · simp only [free,multivariateGaussian,zero_add]; rfl
  have had : ContinuousLinearMap.adjoint B = B :=
    IsSelfAdjoint.adjoint_eq ((CFC.sqrt_nonneg C).isSelfAdjoint.map _)
  have he : B * toEuclideanCLM (𝕜 := ℝ) A * B = 1 := by
    unfold B
    rw [← map_mul,← map_mul,hi',map_one]
  have ht : energy A (e x) = ⟪B x,toEuclideanCLM (𝕜 := ℝ) A (B x)⟫ := by
    rw [real_inner_comm,EuclideanSpace.inner_eq_star_dotProduct,ofLp_toEuclideanCLM]
    simp [energy]; rfl
  rw [ht,← ContinuousLinearMap.adjoint_inner_right,had]
  change ⟪x,(B * toEuclideanCLM (𝕜 := ℝ) A * B) x⟫ = _
  rw [he,one_apply_eq_self,real_inner_self_eq_norm_sq]

end Toda.Density
