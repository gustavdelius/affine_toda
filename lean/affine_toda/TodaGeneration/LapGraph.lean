module

public import TodaGeneration.Orbit
public import TodaGeneration.Potential

/-! The orbit Laplace integral inverts the prescribed weak generator
graph throughout a right half-plane. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

variable {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω : ℝ} {z : ℂ}
variable (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hz : ω < z.re)
include u g hz

omit [SMulCommClass ℂ ℝ E] in
theorem derivative (f : E) :
    HasDerivWithinAt (fun t => U t (lap U z f)) (z • lap U z f - f) (Ici 0) 0 := by
  let F := fun t : ℝ => exp (-z*t) • U t f
  have a : ContinuousWithinAt F (Ioi 0) 0 := by
    have b : Continuous (fun t : ℝ => exp (-z*t)) := by fun_prop
    exact b.continuousWithinAt.smul ((u.strong f 0 le_rfl).mono Ioi_subset_Ici_self)
  have m : StronglyMeasurableAtFilter F (𝓝[>] (0:ℝ)) :=
    ⟨Ioi 0,self_mem_nhdsWithin,(lap_int u g hz f).aestronglyMeasurable⟩
  have d : HasDerivWithinAt (fun t => ∫ x in (0:ℝ)..t, F x) (F 0) (Ici 0) 0 :=
    intervalIntegral.integral_hasDerivWithinAt_right (by simp) m a
  have p : HasDerivAt (fun t : ℝ => exp (z*t)) z (0:ℝ) := by
    simpa using ((hasDerivAt_id' (0:ℝ)).ofReal_comp.const_mul z).cexp
  have q := p.hasDerivWithinAt.smul (d.const_sub (lap U z f))
  have r : F 0 = f := by simp [F,u.zero]
  simp only [r,ofReal_zero,mul_zero,exp_zero,one_smul,intervalIntegral.integral_same,sub_zero,
    add_comm (-f),← sub_eq_add_neg] at q
  exact q.congr_of_mem (fun _ ht => shifted u g hz f ht) (mem_Ici.mpr le_rfl)

omit [SMulCommClass ℂ ℝ E] in
theorem lap_graph :
    ∃ R : E →L[ℂ] E, (∀ f, R f = lap U z f) ∧
      ∀ v f, G v (f - z • v) ↔ R f = v := by
  obtain ⟨R,e⟩ := lap_map u g hz
  refine ⟨R,e,fun v f => ?_⟩
  rw [u.graph,neg_sub]
  constructor
  · intro d
    have a := derivative u g hz v
    rw [← e v] at a
    have b : HasDerivWithinAt (fun t => U t (R v)) (R (z • v - f)) (Ici 0) 0 := by
      have m := (R.restrictScalars ℝ).hasFDerivAt.comp_hasDerivWithinAt 0 d
      refine m.congr_of_mem (fun t ht => ?_) (mem_Ici.mpr le_rfl)
      change U t (R v) = R (U t v)
      rw [e,e,commute u g hz v ht]
    have r := (b.derivWithin (uniqueDiffWithinAt_Ici 0)).symm.trans
      (a.derivWithin (uniqueDiffWithinAt_Ici 0))
    rw [map_sub,map_smul] at r
    rw [sub_eq_add_neg,sub_eq_add_neg] at r
    exact neg_injective (add_left_cancel r)
  · rintro rfl
    rw [e]
    exact derivative u g hz f

end Toda.Generation
