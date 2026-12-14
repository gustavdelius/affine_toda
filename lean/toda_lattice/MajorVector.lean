import PositivePair
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {X : Type} {T : H →L[ℂ] H} {r s : ℝ}
open InnerProductSpace
variable [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

namespace Pair
variable (F : Pair μ H)

def major (x : H) := ∫ p, (‖inner ℂ (F.v p) x‖:ℂ) • F.u p ∂μ

omit [CompleteSpace H] in
theorem int_major (x : H) :
    Integrable (fun p => (‖inner ℂ (F.v p) x‖:ℂ) • F.u p) μ := by
  have h : Continuous (fun y : H => (‖inner ℂ y x‖ : ℂ)) := by fun_prop
  refine (F.int_vec x).norm.mono' ((h.comp_aestronglyMeasurable F.vm).smul F.um)
    (Eventually.of_forall fun p => ?_)
  simp [norm_smul]

variable {F} (hg : F.positive)
include hg

omit [CompleteSpace H] in
omit [IsProbabilityMeasure μ] in
theorem k_norm (p q : X) : ‖inner ℂ (F.v p) (F.u q)‖ = F.k p q := by
  have he : (F.k p q : ℂ) = inner ℂ (F.v p) (F.u q) := Complex.ext rfl (hg p q).1.symm
  rw [← he,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (show 0 < F.k p q from (hg p q).2)]

theorem major_coord (x : H) (p : X) :
    (inner ℂ (F.v p) (F.major x)).re =
      ∫ q, ‖inner ℂ (F.v q) x * inner ℂ (F.v p) (F.u q)‖ ∂μ := by
  have hi := (innerSL ℂ (F.v p)).integrable_comp (F.int_major x)
  simp only [innerSL_apply_apply,inner_smul_right] at hi
  rw [major,← integral_inner (F.int_major x)]
  simp only [inner_smul_right]
  change RCLike.re (∫ q, (‖inner ℂ (F.v q) x‖:ℂ) * inner ℂ (F.v p) (F.u q) ∂μ) = _
  rw [← integral_re hi]
  apply integral_congr_ae
  refine Eventually.of_forall fun q => ?_
  simp [k_norm hg,k]

theorem major_eigen {z : ℂ} {x : H} (he : F.op x = z • x) (p : X) :
    ‖z‖ * ‖inner ℂ (F.v p) x‖ ≤ (inner ℂ (F.v p) (F.major x)).re := by
  rw [major_coord hg]
  refine le_trans ?_ (norm_integral_le_integral_norm _)
  rw [← matrix_element,he,inner_smul_right,norm_mul]

theorem major_subsolution {z : ℂ} {x : H} (he : F.op x = z • x) :
    pos F.v (F.op (F.major x) - (‖z‖:ℂ) • F.major x) := by
  intro p
  rw [inner_sub_right,Complex.sub_re,sub_nonneg,inner_smul_right,Complex.mul_re,
    Complex.ofReal_re,Complex.ofReal_im,zero_mul,sub_zero,major_coord hg,
    coord hg,← integral_const_mul]
  refine integral_mono (((F.int_scalar x (F.v p)).norm).const_mul _) (int_coord hg _ p) ?_
  intro q
  dsimp
  rw [norm_mul,k_norm hg,← mul_assoc]
  exact mul_le_mul_of_nonneg_right (major_eigen hg he q) (hg p q).2.le

theorem spectral_eigen {z : ℂ} (hz : z ∈ spectrum ℂ F.op) (hn : 0 < ‖z‖)
    (rad : spectralRadius ℂ F.op = ENNReal.ofReal ‖z‖) :
    Module.End.HasEigenvalue F.op.toLinearMap (‖z‖:ℂ) := by
  have hn' := norm_pos_iff.mp hn
  obtain ⟨x,hx⟩ := ((F.compact.hasEigenvalue_iff_mem_spectrum hn').mpr hz).exists_hasEigenvector
  have he : F.op x = z • x := hx.apply_eq_smul
  have h : ∃ p, inner ℂ (F.v p) x ≠ 0 := by
    by_contra! hh
    have hm : F.op x = 0 := by simp [apply_op,hh]
    exact smul_ne_zero hn' hx.2 (he.symm.trans hm)
  obtain ⟨p,hp⟩ := h
  apply (F.compact.hasEigenvalue_iff_mem_spectrum (Complex.ofReal_ne_zero.mpr hn.ne')).mpr
  exact cone_spectrum (preserves hg) rad hn.le (major_subsolution hg he)
    ⟨p,(mul_pos hn (norm_pos_iff.mpr hp)).trans_le (major_eigen hg he p)⟩

end Pair
end Toda.Transfer
