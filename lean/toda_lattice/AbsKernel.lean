import Thermal
open Filter Topology MeasureTheory ContinuousLinearMap
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {D : Type} {ν : Measure (Field D)}

theorem abs_mem (x : Slice ν) : MemLp (fun t => (‖x t‖ : ℂ)) 2 ν :=
  (Lp.memLp x).mono (Complex.continuous_ofReal.comp_aestronglyMeasurable
    (Lp.memLp x).aestronglyMeasurable.norm) (Eventually.of_forall fun t => by simp)

def absolute (x : Slice ν) : Slice ν := (abs_mem x).toLp _

theorem abs_ae (x : Slice ν) : ⇑(absolute x) =ᵐ[ν] fun t => (‖x t‖ : ℂ) :=
  (abs_mem x).coeFn_toLp

theorem abs_bound (x : Slice ν) : ‖absolute x‖ ≤ ‖x‖ := by
  apply Lp.norm_le_norm_of_ae_le
  filter_upwards [abs_ae x] with t ht
  simp [ht]

variable [Fintype D] [IsProbabilityMeasure ν]

theorem abs_matrix (m b : Factor D) (he : ∀ t, b.f t = (‖m.f t‖ : ℂ))
    (x y : Slice ν) :
    ‖inner ℂ y ((m.pair ν).op x)‖ ≤ ‖inner ℂ (absolute y) ((b.pair ν).op (absolute x))‖ := by
  rw [Factor.kernel_matrix,Factor.kernel_matrix]
  let f := fun z : Field D × Field D => m.kernel z.1 z.2 * (x z.2 * conj (y z.1))
  have hh : (∫ z, b.kernel z.1 z.2 * (absolute x z.2 * conj (absolute y z.1)) ∂ν.prod ν) =
      ((∫ z, ‖f z‖ ∂ν.prod ν : ℝ) : ℂ) := by
    rw [← integral_complex_ofReal]
    apply integral_congr_ae
    filter_upwards [Measure.quasiMeasurePreserving_fst.ae_eq_comp (abs_ae y),
      Measure.quasiMeasurePreserving_snd.ae_eq_comp (abs_ae x)] with z hy hx
    simp only [Function.comp_apply] at hy hx
    simp only [f,Factor.kernel,hx,hy,he,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (Real.exp_pos _),norm_mul,Complex.ofReal_mul,RCLike.norm_conj,Complex.conj_ofReal]
  rw [hh,Complex.norm_real,Real.norm_eq_abs]
  exact (norm_integral_le_integral_norm f).trans (le_abs_self _)

theorem abs_op (m b : Factor D) (he : ∀ t, b.f t = (‖m.f t‖ : ℂ)) :
    ‖(m.pair ν).op‖ ≤ ‖(b.pair ν).op‖ := by
  apply opNorm_le_bound _ (norm_nonneg _)
  intro x
  let y := (m.pair ν).op x
  by_cases hz : y = 0
  · change ‖y‖ ≤ _
    rw [hz,norm_zero]; positivity
  apply le_of_mul_le_mul_left _ (norm_pos_iff.mpr hz)
  calc
    ‖y‖ * ‖y‖ = ‖inner ℂ y y‖ := by rw [inner_self_eq_norm_sq_to_K,norm_pow,RCLike.norm_ofReal,abs_of_nonneg (norm_nonneg _),sq]
    _ ≤ _ := abs_matrix m b he x y
    _ ≤ ‖absolute y‖ * ‖(b.pair ν).op (absolute x)‖ := norm_inner_le_norm _ _
    _ ≤ _ := by
      exact mul_le_mul (abs_bound y) (((b.pair ν).op.le_opNorm _).trans
        (mul_le_mul_of_nonneg_left (abs_bound x) (norm_nonneg _))) (norm_nonneg _) (norm_nonneg _)

end Toda.Transfer
