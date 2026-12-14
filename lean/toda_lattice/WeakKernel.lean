import Waves
open Filter Topology ContinuousLinearMap MeasureTheory ProbabilityTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

namespace Factor
variable (m : Factor D) {ν : Measure (Field D)} [IsProbabilityMeasure ν]

def kernel (s t : Field D) : ℂ := m.f s * (Real.exp (-‖s-t‖^2/2):ℂ) * m.f t

theorem kernel_matrix (x y : Slice ν) :
    inner ℂ y ((m.pair ν).op x) =
      ∫ z : Field D × Field D, m.kernel z.1 z.2 * (x z.2 * conj (y z.1)) ∂ν.prod ν := by
  let A := fun (p : Field D) (z : Field D × Field D) =>
    m.plane p z.1 * conj (m.bar.plane p z.2) * (x z.2 * conj (y z.1))
  let μ := stdGaussian (Field D)
  have hi : Integrable A.uncurry (μ.prod (ν.prod ν)) := by
    have hx := ((Lp.memLp x).integrable (by norm_num)).norm
    have hy := ((Lp.memLp y).integrable (by norm_num)).norm
    refine ((hy.mul_prod hx).comp_snd μ).mono' ?_ (Eventually.of_forall fun z => ?_)
    · apply Measurable.aestronglyMeasurable
      have hm := m.cont.measurable
      have hn := m.bar.cont.measurable
      have hg := (Lp.stronglyMeasurable x).measurable
      have hh := (Lp.stronglyMeasurable y).measurable
      unfold Function.uncurry A plane vertex
      fun_prop
    simp only [Function.uncurry,A,norm_mul,RCLike.norm_conj]
    rw [mul_comm ‖x _‖]
    exact mul_le_of_le_one_left (by positivity)
      ((mul_le_of_le_one_left (norm_nonneg _) (m.bound_plane _ _)).trans (m.bar.bound_plane _ _))
  have he (p : Field D) :
      inner ℂ ((m.pair ν).v p) x * inner ℂ y ((m.pair ν).u p) =
        ∫ z, A p z ∂ν.prod ν := by
    change inner ℂ (m.bar.wave ν p) x * inner ℂ y (m.wave ν p) = _
    rw [L2.inner_def,L2.inner_def,mul_comm,← integral_prod_mul]
    apply integral_congr_ae
    filter_upwards [Measure.quasiMeasurePreserving_fst.ae_eq_comp (m.ae_wave ν p),Measure.quasiMeasurePreserving_snd.ae_eq_comp (m.bar.ae_wave ν p)]
      with z hz hw
    simp only [Function.comp_apply] at hz hw
    simp only [RCLike.inner_apply,hz,hw,A]
    ring
  rw [Pair.matrix_element]
  simp_rw [he]
  rw [integral_integral_swap hi]
  apply integral_congr_ae
  refine Eventually.of_forall fun z => ?_
  dsimp only [A,kernel,μ]
  rw [integral_mul_const,kinetic]

end Factor
end Toda.Transfer
