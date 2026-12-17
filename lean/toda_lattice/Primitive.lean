import Hamiltonian
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
open Filter Topology Set MeasureTheory
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {U : ℝ → H →L[ℂ] H}

def path (U : ℝ → H →L[ℂ] H) (v : H) (t : ℝ) := U (max t 0) v
def primitive (U : ℝ → H →L[ℂ] H) (v : H) (t : ℝ) := ∫ s in (0:ℝ)..t, path U v s

omit [CompleteSpace H] in
theorem path_continuous (h : Evolution U) (v : H) : Continuous (path U v) :=
  (orbit_continuous h v).comp_continuous (continuous_id.max continuous_const)
    (fun t => le_max_right t 0)

theorem primitive_deriv (h : Evolution U) (v : H) (t : ℝ) :
    HasDerivAt (primitive U v) (path U v t) t := by
  have hc := path_continuous h v
  exact intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable _ _)
    hc.aestronglyMeasurable.stronglyMeasurableAtFilter hc.continuousAt

theorem shift_integral (h : Evolution U) (v : H) (t s : ℝ) (ht : 0 ≤ t) (hs : 0 ≤ s) :
    U s (primitive U v t) = primitive U v (s+t) - primitive U v s := by
  have hc := path_continuous h v
  have hi := hc.intervalIntegrable (μ := volume)
  unfold primitive
  rw [← (U s).intervalIntegral_comp_comm (hi 0 t),
    ← intervalIntegral.integral_add_adjacent_intervals (hi 0 s) (hi s (s+t)),
    add_sub_cancel_left]
  have he : (∫ x in (0:ℝ)..t, U s (path U v x)) = ∫ x in (0:ℝ)..t, path U v (s+x) := by
    refine intervalIntegral.integral_congr ?_
    intro x hx
    rw [uIcc_of_le ht] at hx
    simp only [path,max_eq_left hx.1,max_eq_left (add_nonneg hs hx.1),
      h.add s x hs hx.1,mul_apply_eq_comp]
  rw [he,intervalIntegral.integral_comp_add_left,add_zero]

theorem integrated_pair (h : Evolution U) (v : H) (t : ℝ) (ht : 0 ≤ t) :
    (primitive U v t,v - U t v) ∈ (hamiltonian U).graph := by
  rw [energy_iff,neg_sub]
  have ha : HasDerivAt (fun s => primitive U v (s+t)) (U t v) 0 := by
    have he := (primitive_deriv h v (0+t)).scomp (0:ℝ) ((hasDerivAt_id' (0:ℝ)).add_const t)
    simpa [Function.comp_def,path,ht] using he
  have hb : HasDerivAt (primitive U v) v 0 := by simpa [path,h.zero] using primitive_deriv h v 0
  exact (ha.sub hb).hasDerivWithinAt.congr_of_mem (fun s hs => shift_integral h v t s ht hs) Set.self_mem_Ici

end Toda.Transfer
