import PeriodicTrace

open MeasureTheory Filter Toda.Transfer
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {D : Type} [Fintype D] {ν : Measure (Field D)} [IsProbabilityMeasure ν]

/-- Apply the weak kernel identity to a pair of representatives. -/
theorem act {v w : Slice ν} {f g : Field D → ℂ}
    (hf : ⇑v =ᵐ[ν] f) (hg : ⇑w =ᵐ[ν] g)
    (he : ∀ x, (∫ y, (Real.exp (-‖x-y‖^2/2):ℂ) * f y ∂ν) = g x) :
    ((freeHalf D).pair ν).op v = w := by
  apply ext_inner_left ℂ
  intro u
  let A := fun z : Field D × Field D =>
    (Real.exp (-‖z.1-z.2‖^2/2):ℂ) * (v z.2 * conj (u z.1))
  have hi : Integrable A (ν.prod ν) := by
    have hv := ((Lp.memLp v).integrable (by norm_num)).norm
    have hu := ((Lp.memLp u).integrable (by norm_num)).norm
    refine (hu.mul_prod hv).mono' ?_ (Eventually.of_forall fun z => ?_)
    · have hm := (Lp.stronglyMeasurable v).measurable
      have hn := (Lp.stronglyMeasurable u).measurable
      unfold A
      apply Measurable.aestronglyMeasurable
      fun_prop
    simp only [A,norm_mul,RCLike.norm_conj,Complex.norm_real,Real.norm_eq_abs,
      abs_of_pos (Real.exp_pos _)]
    rw [mul_comm ‖v _‖]
    exact mul_le_of_le_one_left (by positivity) (Real.exp_le_one_iff.mpr (by
      exact div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (sq_nonneg _)) two_pos.le))
  rw [Factor.kernel_matrix,L2.inner_def]
  simp only [Factor.kernel,freeHalf,one_mul,mul_one]
  rw [integral_prod A hi]
  apply integral_congr_ae
  filter_upwards [hg] with x hx
  rw [RCLike.inner_apply,hx,← he,← integral_mul_const]
  apply integral_congr_ae
  filter_upwards [hf] with y hy
  simp only [A,hy,mul_assoc]

end Toda.Cylinder.Sine
