module

public import TodaGeneration.Laplace

/-! Vector integration gives a bounded resolvent, even before we have
established continuity of the operator-valued evolution. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

variable {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω : ℝ} {z : ℂ}
variable (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hz : ω < z.re)
include u g hz

omit [CompleteSpace E] [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] in
theorem lap_map : ∃ R : E →L[ℂ] E, ∀ f, R f = lap U z f := by
  have i := lap_int u g hz
  let L : E →ₗ[ℂ] E := {
    toFun := lap U z
    map_add' := by
      intro f h
      simp only [lap,map_add,smul_add]
      rw [integral_add (i f) (i h)]
    map_smul' := by
      intro c f
      rw [RingHom.id_apply,lap,lap,← integral_smul]
      exact setIntegral_congr_fun measurableSet_Ioi fun t _ => by
        rw [map_smul,smul_comm]
  }
  let p := fun t : ℝ => C * Real.exp ((ω-z.re)*t)
  have a : IntegrableOn p (Ioi 0) := (integrableOn_exp_mul_Ioi (sub_neg.mpr hz) 0).const_mul C
  have b (f : E) : ‖L f‖ ≤ (∫ t in Ioi (0:ℝ), p t) * ‖f‖ := by
    rw [← integral_mul_const]
    refine norm_integral_le_of_norm_le (a.mul_const _) ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    exact lap_bound g z f ht
  exact ⟨L.mkContinuous _ b,fun _ => rfl⟩

omit [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] in
theorem commute (f : E) {t : ℝ} (ht : 0 ≤ t) :
    U t (lap U z f) = lap U z (U t f) := by
  rcases ht.eq_or_lt with e|e
  · simp [← e,u.zero]
  rw [lap,lap,← (U t).integral_comp_comm (lap_int u g hz f)]
  refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
  have p : U t * U x = U x * U t := by
    rw [← u.law t x e hx,← u.law x t hx e,add_comm]
  rw [map_smul]
  exact congrArg (exp (-z*x) • ·) (DFunLike.congr_fun p f)

omit [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] in
theorem shifted (f : E) {t : ℝ} (ht : 0 ≤ t) :
    U t (lap U z f) = exp (z*t) •
      (lap U z f - ∫ x in (0:ℝ)..t, exp (-z*x) • U x f) := by
  rcases ht.eq_or_lt with e|e
  · simp [← e,u.zero]
  have j := lap_int u g hz f
  rw [lap,← (U t).integral_comp_comm j,← intervalIntegral.integral_Ioi_sub_Ioi j e.le,
    sub_sub_cancel,Heat.translate_tail _ t,← integral_smul]
  refine setIntegral_congr_fun (measurableSet_Ioi (a := (0:ℝ))) fun x hx => ?_
  rw [map_smul,smul_smul,← exp_add,ofReal_add,show z*t + -z*((t:ℂ)+(x:ℂ)) = -z*x by ring,
    u.law t x e hx]
  rfl

end Toda.Generation
