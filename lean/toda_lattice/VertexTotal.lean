import Waves
import Mathlib.MeasureTheory.Function.AEEqOfLIntegral

open MeasureTheory Filter Toda.Transfer
open scoped ENNReal ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {D : Type} [Fintype D] {μ : Measure (Field D)} [IsFiniteMeasure μ]

omit [IsFiniteMeasure μ] in
theorem vertex_mul {f : Field D → ℂ} (hf : Integrable f μ) (p : Field D) :
    Integrable (fun x => f x * vertex p x) μ :=
  hf.mul_bdd (continuous_vertex p).aestronglyMeasurable
    (Eventually.of_forall fun x => (norm_vertex p x).le)

omit [IsFiniteMeasure μ] in
theorem density_char {f : Field D → ℝ} (hf : Integrable f μ)
    (hp : ∀ x, 0 ≤ f x) (p : Field D) :
    charFun (μ.withDensity (fun x => ENNReal.ofReal (f x))) p =
      ∫ x, (f x:ℂ) * vertex p x ∂μ := by
  change (∫ x, vertex p x ∂μ.withDensity (fun x => ENNReal.ofReal (f x))) = _
  rw [integral_withDensity_eq_integral_toReal_smul₀ hf.aemeasurable.ennreal_ofReal
    (Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)]
  simp only [ENNReal.toReal_ofReal (hp _),Complex.real_smul]

theorem real_unique {f : Field D → ℝ} (hf : Integrable f μ)
    (hz : ∀ p, (∫ x, (f x:ℂ) * vertex p x ∂μ) = 0) :
    ∀ᵐ x ∂μ, f x = 0 := by
  let g := fun x => ‖f x‖ + f x
  have hg : Integrable g μ := hf.norm.add hf
  have hp (x) : 0 ≤ g x := by
    unfold g
    rw [Real.norm_eq_abs]
    linarith [neg_le_abs (f x)]
  have := isFiniteMeasure_withDensity_ofReal hg.2
  have := isFiniteMeasure_withDensity_ofReal hf.norm.2
  have he : μ.withDensity (fun x => ENNReal.ofReal (g x)) =
      μ.withDensity (fun x => ENNReal.ofReal ‖f x‖) := by
    apply Measure.ext_of_charFun
    funext p
    rw [density_char hg hp,density_char hf.norm (fun _ => norm_nonneg _)]
    simp only [g,Complex.ofReal_add,add_mul]
    rw [integral_add (vertex_mul (f := fun x => (‖f x‖:ℂ)) hf.norm.ofReal p) (vertex_mul (f := fun x => (f x:ℂ)) hf.ofReal p),hz,add_zero]
  have hh := (withDensity_eq_iff_of_sigmaFinite hg.aemeasurable.ennreal_ofReal
    hf.norm.aemeasurable.ennreal_ofReal).mp he
  filter_upwards [hh] with x hx
  have he' := (ENNReal.ofReal_eq_ofReal_iff (hp x) (norm_nonneg (f x))).mp hx
  exact add_left_cancel (he'.trans (add_zero ‖f x‖).symm)

omit [Fintype D] [IsFiniteMeasure μ] in
theorem conj_int {f : Field D → ℂ} (hf : Integrable f μ) :
    Integrable (fun x => conj (f x)) μ :=
  hf.norm.mono' (Complex.continuous_conj.comp_aestronglyMeasurable hf.aestronglyMeasurable)
    (Eventually.of_forall fun _ => (RCLike.norm_conj _).le)

theorem re_unique {f : Field D → ℂ} (hf : Integrable f μ)
    (hz : ∀ p, (∫ x, f x * vertex p x ∂μ) = 0) :
    ∀ᵐ x ∂μ, (f x).re = 0 := by
  apply real_unique (f := fun x => (f x).re) hf.re
  intro p
  have h (x) : ((f x).re : ℂ) * vertex p x =
      (f x * vertex p x + conj (f x * vertex (-p) x)) / 2 := by
    rw [vertex_neg,map_mul,starRingEnd_self_apply,← add_mul,Complex.re_eq_add_conj]
    ring
  simp_rw [h]
  rw [integral_div,integral_add (vertex_mul hf p) (conj_int (vertex_mul hf (-p))),
    integral_conj,hz,hz,map_zero,add_zero,zero_div]

theorem vertex_unique {f : Field D → ℂ} (hf : Integrable f μ)
    (hz : ∀ p, (∫ x, f x * vertex p x ∂μ) = 0) :
    ∀ᵐ x ∂μ, f x = 0 := by
  have hi (p) : (∫ x, (Complex.I * f x) * vertex p x ∂μ) = 0 := by
    simp_rw [mul_assoc]
    rw [integral_const_mul,hz,mul_zero]
  filter_upwards [re_unique hf hz,re_unique (hf.const_mul Complex.I) hi] with x hx hy
  exact Complex.ext hx (by simpa using hy)

end Toda.Cylinder.Sine
