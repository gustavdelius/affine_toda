module

public import TodaGeneration.Base
public import Mathlib.MeasureTheory.Integral.Prod

/-! Reorder two positive-time integrals through the triangle 0 < t < x.
Integrability is only required for the individual vector orbit and its moment. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter MeasureTheory Set
open Toda.Laplace (ν)
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

theorem time_triangle {g : ℝ → E} (i : Integrable g ν)
    (j : Integrable (fun x : ℝ => x • g x) ν) :
    (∫ x, x • g x ∂ν) = ∫ t, ∫ u, g (t+u) ∂ν ∂ν := by
  let F (x t : ℝ) := (Iio x).indicator (fun _ => g x) t
  have p (x : ℝ) (v : E) (hx : 0 < x) :
      (∫ t, (Iio x).indicator (fun _ => v) t ∂ν) = x • v := by
    rw [integral_indicator measurableSet_Iio,Measure.restrict_restrict measurableSet_Iio,
      inter_comm,Ioi_inter_Iio,setIntegral_const,Real.volume_real_Ioo_of_le hx.le,sub_zero]
  have a : Integrable (Function.uncurry F) (ν.prod ν) := by
    have b : AEStronglyMeasurable (Function.uncurry F) (ν.prod ν) :=
      i.1.comp_fst.indicator (measurableSet_lt measurable_snd measurable_fst)
    refine (integrable_prod_iff b).mpr ⟨Eventually.of_forall fun x => ?_,?_⟩
    · exact (integrableOn_const (μ := ν) (s := Iio x) (C := g x) (by
        rw [Measure.restrict_apply measurableSet_Iio,inter_comm,Ioi_inter_Iio]
        exact measure_Ioo_lt_top.ne)).integrable_indicator measurableSet_Iio
    refine j.norm.congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    change ‖x • g x‖ = ∫ t, ‖F x t‖ ∂ν
    simp only [F,norm_indicator_eq_indicator_norm,norm_smul,Real.norm_eq_abs,
      abs_of_pos (show 0 < x from hx)]
    rw [integral_indicator measurableSet_Iio,Measure.restrict_restrict measurableSet_Iio,
      inter_comm,Ioi_inter_Iio,setIntegral_const,Real.volume_real_Ioo_of_le
        (show 0 < x from hx).le,sub_zero,smul_eq_mul]
  trans ∫ x, ∫ t, F x t ∂ν ∂ν
  · apply integral_congr_ae
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx using (p x (g x) hx).symm
  rw [integral_integral_swap a]
  apply integral_congr_ae
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  have e : (fun x => F x t) = (Ioi t).indicator g := by
    funext x
    simp [F,indicator]
  rw [e,integral_indicator measurableSet_Ioi,Measure.restrict_restrict measurableSet_Ioi,
    inter_eq_left.mpr (Ioi_subset_Ioi (show 0 < t from ht).le)]
  exact Heat.translate_tail g t

end Toda.Generation
