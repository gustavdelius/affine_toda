module

public import TodaSheet.SchurBounds

/-! The Schur estimate on L² equivalence classes. -/
@[expose] public section
noncomputable section
namespace Toda.Schur
open MeasureTheory Filter

variable {K : ℝ → ℝ → ℂ} {B : ℝ} (b : Mass K B)
include b

theorem major (f : H) :
    ∀ᵐ x : ℝ, ‖‖action K f x‖ ^ 2‖ ≤ B * ∫ t, moment K f x t := by
  filter_upwards [(moment_int b f).prod_right_ae] with x hx
  rw [Real.norm_of_nonneg (sq_nonneg _)]
  exact weighted b f x hx

theorem square (f : H) : MemLp (action K f) 2 volume := by
  have c : AEStronglyMeasurable (fun z : ℝ × ℝ => K z.1 z.2 * f z.2) (volume.prod volume) :=
    b.c.aestronglyMeasurable.mul (Lp.aestronglyMeasurable f).aemeasurable.comp_snd.aestronglyMeasurable
  have a : AEStronglyMeasurable (action K f) volume := c.integral_prod_right'
  exact (memLp_two_iff_integrable_sq_norm a).mpr
    (((moment_int b f).integral_prod_left.const_mul B).mono' (a.norm.pow 2) (major b f))

theorem estimate (f g : H) (a : g =ᵐ[volume] action K f) : ‖g‖ ≤ B * ‖f‖ := by
  apply le_of_sq_le_sq _ (mul_nonneg b.p.le (norm_nonneg _))
  rw [NuclearDet.square g a,mul_pow,NuclearDet.square f EventuallyEq.rfl]
  have d := integral_mono_ae (square b f).norm.integrable_sq
    ((moment_int b f).integral_prod_left.const_mul B) (by
      filter_upwards [major b f] with x hx using (Real.le_norm_self _).trans hx)
  refine d.trans (le_of_eq ?_)
  change (∫ x, B * ∫ t, moment K f x t) = _
  rw [integral_const_mul,integral_integral_swap (moment_int b f)]
  have e (t) : (∫ x, moment K f x t) = B * ‖f t‖^2 := by
    unfold moment
    rw [integral_mul_const,(b.s t).2]
  simp_rw [e]
  rw [integral_const_mul,sq,mul_assoc]

def linear (b : Mass K B) : H →ₗ[ℂ] H where
  toFun u := (square b u).toLp _
  map_add' u v := by
    apply Lp.ext
    filter_upwards [(square b (u+v)).coeFn_toLp,(square b u).coeFn_toLp,
      (square b v).coeFn_toLp,Lp.coeFn_add ((square b u).toLp _) ((square b v).toLp _)]
      with x a l c d
    rw [a,d,Pi.add_apply,l,c]
    unfold action
    rw [← integral_add (row b u x) (row b v x)]
    apply integral_congr_ae
    filter_upwards [Lp.coeFn_add u v] with y e
    simp only [e,Pi.add_apply,mul_add]
  map_smul' c u := by
    apply Lp.ext
    filter_upwards [(square b (c • u)).coeFn_toLp,(square b u).coeFn_toLp,
      Lp.coeFn_smul c ((square b u).toLp _)] with x a l d
    rw [a,RingHom.id_apply,d,Pi.smul_apply,l,smul_eq_mul]
    unfold action
    rw [← integral_const_mul]
    apply integral_congr_ae
    filter_upwards [Lp.coeFn_smul c u] with y e
    simp only [e,Pi.smul_apply,smul_eq_mul,mul_left_comm]

theorem solve : ∃ R : H →L[ℂ] H, ∀ f : H, R f =ᵐ[volume] fun x => ∫ t, K x t * f t :=
  ⟨(linear b).mkContinuous B (fun f => estimate b f _ (square b f).coeFn_toLp),
    fun f => (square b f).coeFn_toLp⟩

end Toda.Schur
