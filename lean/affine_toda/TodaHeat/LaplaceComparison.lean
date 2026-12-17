module

public import TodaHeat.LaplaceShift
public import TodaHeat.LaplaceBridge

/-! Recover the trace on positive times from convergence of the
unweighted Laplace integrals and a uniform quadratic bound. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set
open Toda.Laplace (ν)

theorem compare_observations {F : ℕ → ℝ → ℂ} {H T : ℝ → ℂ} {c C : ℝ}
    (h : ContinuousOn H (Ioi 0)) (a : ContinuousOn T (Ioi 0))
    (l : ∀ t, 0 < t → Tendsto (fun n => F n t) atTop (𝓝 (H t)))
    (b : ∀ n t, 0 < t → ‖((Real.exp (-c*t)*t^2 : ℝ) : ℂ) * F n t‖ ≤ C)
    (d : ∀ᶠ s : ℝ in atTop, Integrable (weighted T s) ν ∧
      (∀ n, Integrable (weighted (F n) s) ν) ∧
      Tendsto (fun n => ∫ t, weighted (F n) s t ∂ν) atTop (𝓝 (∫ t, weighted T s t ∂ν))) :
    EqOn H T (Ioi 0) := by
  have w : Continuous multiplier := by unfold multiplier; fun_prop
  suffices e : EqOn (fun t => multiplier t * H t) (fun t => multiplier t * T t) (Ioi 0) by
    intro t ht
    have p : 0 < 1 - Real.exp (-t) :=
      sub_pos.mpr (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr ht))
    exact mul_left_cancel₀ (show multiplier t ≠ 0 from
      Complex.ofReal_ne_zero.mpr (by positivity)) (e ht)
  apply Laplace.unique (w.continuousOn.mul h) (w.continuousOn.mul a)
  obtain ⟨r,k⟩ := eventually_atTop.mp d
  filter_upwards [eventually_ge_atTop r,eventually_gt_atTop c] with s hs hc
  obtain ⟨i,j,x⟩ := k s hs
  obtain ⟨i₁,j₁,y⟩ := k (s+1) (by linarith)
  obtain ⟨i₂,j₂,z⟩ := k (s+2) (by linarith)
  obtain ⟨g,q⟩ := shifted_integral i i₁ i₂
  have f (n : ℕ) := shifted_integral (j n) (j₁ n) (j₂ n)
  let W := fun n => weighted (fun t => multiplier t * F n t) s
  let V := weighted (fun t => multiplier t * H t) s
  have m (n : ℕ) : AEStronglyMeasurable (W n) ν := (f n).1.1
  have p : ∀ᵐ t ∂ν, Tendsto (fun n => W n t) atTop (𝓝 (V t)) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    exact ((l t ht).const_mul _).const_mul _
  have u : Integrable (fun t => Real.exp ((c-s)*t) * C) ν :=
    (integrableOn_exp_mul_Ioi (sub_neg.mpr hc) 0).mul_const _
  have v (n : ℕ) : ∀ᵐ t ∂ν, ‖W n t‖ ≤ Real.exp ((c-s)*t) * C := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    exact shifted_bound (F := F n) ht (b n t ht)
  have v' : Integrable V ν := by
    refine u.mono' (aestronglyMeasurable_of_tendsto_ae _ m p) ?_
    filter_upwards [p,ae_all_iff.mpr v] with t ht b'
    exact le_of_tendsto ht.norm (Eventually.of_forall b')
  refine ⟨v',g,?_⟩
  change (∫ t, V t ∂ν) = ∫ t, weighted (fun t => multiplier t * T t) s t ∂ν
  rw [q]
  apply tendsto_nhds_unique (tendsto_integral_of_dominated_convergence _ m u v p)
  exact ((x.sub (y.const_mul 2)).add z).congr'
    (Eventually.of_forall fun n => (f n).2.symm)

end Toda.Heat
