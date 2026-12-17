module

public import TodaHeat.LaplaceGeneratorBase
public import Mathlib.Analysis.Calculus.TangentCone.Real

/-! The Laplace integral inverts the generator equation in both
directions. Only strong right continuity at time zero is needed. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set Complex
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [NormedSpace ℂ E] [SMulCommClass ℂ ℝ E] [IsScalarTower ℝ ℂ E] [CompleteSpace E]
  {U : ℝ → E →L[ℂ] E} {z : ℂ}

theorem generator (law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u)
    (e : U 0 = 1) (c : ∀ f, ContinuousWithinAt (fun t => U t f) (Ici 0) 0)
    (i : IntegrableOn (weightedOp U z) (Ioi 0)) (f : E) :
    HasDerivWithinAt (fun t => U t (lapOp U z f)) (z • lapOp U z f - f) (Ici 0) 0 := by
  let g := fun t => weightedOp U z t f
  have a : ContinuousWithinAt g (Ioi 0) 0 := by
    have b : Continuous (fun t : ℝ => exp (-z*t)) := by fun_prop
    exact b.continuousWithinAt.smul ((c f).mono Ioi_subset_Ici_self)
  have m : StronglyMeasurableAtFilter g (𝓝[>] (0:ℝ)) :=
    ⟨Ioi 0,self_mem_nhdsWithin,(vector_integral i f).1.aestronglyMeasurable⟩
  have d : HasDerivWithinAt (fun t => ∫ x in (0:ℝ)..t, g x) (g 0) (Ici 0) 0 :=
    intervalIntegral.integral_hasDerivWithinAt_right (by simp) m a
  have p : HasDerivAt (fun t : ℝ => exp (z*t)) z (0:ℝ) := by
    simpa using ((hasDerivAt_id' (0:ℝ)).ofReal_comp.const_mul z).cexp
  have q := p.hasDerivWithinAt.smul (d.const_sub (lapOp U z f))
  have r : g 0 = f := by simp [g,weightedOp,e]
  simp only [r,ofReal_zero,mul_zero,exp_zero,one_smul,intervalIntegral.integral_same,sub_zero,
    add_comm (-f),← sub_eq_add_neg] at q
  exact q.congr_of_mem (fun _ ht => lap_shift law e i f ht) (mem_Ici.mpr le_rfl)

theorem generator_iff (law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u)
    (e : U 0 = 1) (c : ∀ f, ContinuousWithinAt (fun t => U t f) (Ici 0) 0)
    (i : IntegrableOn (fun t : ℝ => exp (-z*t) • U t) (Ioi 0)) (f v : E) :
    HasDerivWithinAt (fun t => U t v) (z • v - f) (Ici 0) 0 ↔
      (∫ t in Ioi (0:ℝ), exp (-z*t) • U t) f = v := by
  change _ ↔ lapOp U z f = v
  constructor
  · intro d
    have a := generator law e c (z := z) i v
    have b : HasDerivWithinAt (fun t => U t (lapOp U z v))
        (lapOp U z (z • v - f)) (Ici 0) 0 := by
      have m := ((lapOp U z).restrictScalars ℝ).hasFDerivAt.comp_hasDerivWithinAt 0 d
      exact m.congr_of_mem (fun t ht => lap_commute law e (z := z) i v ht) (mem_Ici.mpr le_rfl)
    have r := (b.derivWithin (uniqueDiffWithinAt_Ici 0)).symm.trans
      (a.derivWithin (uniqueDiffWithinAt_Ici 0))
    rw [map_sub,map_smul] at r
    rw [sub_eq_add_neg,sub_eq_add_neg] at r
    exact neg_injective (add_left_cancel r)
  · rintro rfl
    exact generator law e c (z := z) i f

end Toda.Heat
