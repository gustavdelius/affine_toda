import FockVectors
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {I : Type}

theorem strong_modes {x : ℕ → Space I} {v : Space I}
    (hc : ∀ i, Tendsto (fun j => x j i) atTop (𝓝 (v i)))
    (hb : ∀ᶠ j in atTop, ∀ i, ‖x j i - v i‖ ≤ ‖v i‖) : Tendsto x atTop (𝓝 v) := by
  have hp : 0 < (2 : ENNReal).toReal := by norm_num
  have hs : Summable (fun i => ‖v i‖^2) := by
    simpa using (lp.memℓp v).summable hp
  have ht : Tendsto (fun j => ∑' i, ‖x j i-v i‖^2) atTop (𝓝 (∑' _ : I, (0:ℝ))) := by
    refine tendsto_tsum_of_dominated_convergence hs ?_ ?_
    · intro i
      simpa using (((hc i).sub_const (v i)).norm.pow 2)
    filter_upwards [hb] with j hj i
    rw [Real.norm_eq_abs,abs_of_nonneg (sq_nonneg _)]
    exact pow_le_pow_left₀ (norm_nonneg _) (hj i) _
  have he (j) : ‖x j-v‖^2 = ∑' i, ‖x j i-v i‖^2 := by
    simpa using lp.norm_rpow_eq_tsum hp (x j-v)
  simp_rw [← he] at ht
  rw [tendsto_iff_norm_sub_tendsto_zero]
  simpa [Real.sqrt_sq (norm_nonneg _)] using ht.sqrt

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

theorem dense_contractions {A : ℕ → E →L[ℂ] E} {v : E} {x : ℕ → E}
    (ha : ∀ j, ‖A j‖ ≤ 1) (hx : Tendsto x atTop (𝓝 v))
    (hd : ∀ ε : ℝ, 0 < ε → ∃ y, dist v y < ε ∧ Tendsto (fun j => A j y) atTop (𝓝 y)) :
    Tendsto (fun j => A j (x j)) atTop (𝓝 v) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  have hp : 0 < ε/4 := by positivity
  obtain ⟨y,hy,ht⟩ := hd _ hp
  filter_upwards [Metric.tendsto_nhds.mp hx _ hp,Metric.tendsto_nhds.mp ht _ hp]
    with j hxj htj
  have h : dist (A j (x j)) (A j y) ≤ dist (x j) y := by
    rw [dist_eq_norm,dist_eq_norm,← map_sub]
    exact ((A j).le_opNorm _).trans (mul_le_of_le_one_left (norm_nonneg _) (ha j))
  linarith [dist_triangle (A j (x j)) (A j y) v,dist_triangle (A j y) y v,
    dist_triangle (x j) v y,dist_comm y v]

end Toda.Cylinder.Sine
