import SmallCoupling

open Filter Topology Finset
noncomputable section
set_option autoImplicit false
namespace Toda.Spectral

def avg (z : ℂ) (n : ℕ) := (∑ j ∈ range n, z ^ (j+1)) / n

theorem power_norm {z : ℂ} (hz : ‖z‖ ≤ 1) (j : ℕ) : ‖z ^ (j+1)‖ ≤ ‖z‖ := by
  rw [norm_pow, pow_succ]
  exact mul_le_of_le_one_left (norm_nonneg _) (pow_le_one₀ (norm_nonneg _) hz)

theorem avg_norm {z : ℂ} (hz : ‖z‖ ≤ 1) (n : ℕ) : ‖avg z n‖ ≤ ‖z‖ := by
  by_cases hn : n = 0
  · simp [avg, hn]
  rw [avg, norm_div, Complex.norm_natCast, div_le_iff₀ (by positivity)]
  refine (norm_sum_le _ _).trans ?_
  simpa [mul_comm] using (sum_le_sum (s := range n) (fun j _ => power_norm hz j))

theorem avg_zero {z : ℂ} (hz : ‖z‖ ≤ 1) (hne : z ≠ 1) :
    Tendsto (avg z) atTop (𝓝 0) := by
  apply squeeze_zero_norm (a := fun n : ℕ => (2 / ‖z - 1‖ * ‖z‖) / n)
  · intro n
    simp only [avg, pow_succ, ← sum_mul, geom_sum_eq hne, norm_div, norm_mul,
      Complex.norm_natCast]
    have h : ‖z ^ n - 1‖ ≤ 2 := by
      refine (norm_sub_le _ _).trans ?_
      rw [norm_pow, norm_one]
      linarith [pow_le_one₀ (norm_nonneg _) hz (n := n)]
    gcongr
  · exact tendsto_const_nhds.div_atTop tendsto_natCast_atTop_atTop

theorem avg_one : Tendsto (avg 1) atTop (𝓝 1) := by
  apply tendsto_const_nhds.congr'
  filter_upwards [eventually_gt_atTop 0] with n hn
  simp [avg, hn.ne']

variable {I : Type} {z : I → ℂ}

theorem summable_power (hs : Summable fun i => ‖z i‖) (hu : ∀ i, ‖z i‖ ≤ 1) (j : ℕ) :
    Summable fun i => z i ^ (j+1) :=
  .of_norm_bounded hs fun i => power_norm (hu i) j

theorem avg_tsum (hs : Summable fun i => ‖z i‖) (hu : ∀ i, ‖z i‖ ≤ 1) (n : ℕ) :
    (∑' i, avg (z i) n) = (∑ j ∈ range n, ∑' i, z i ^ (j+1)) / n := by
  have h (j : ℕ) (_ : j ∈ range n) := summable_power hs hu j
  simp only [avg, div_eq_mul_inv]
  rw [Summable.tsum_mul_right _ (summable_sum h), Summable.tsum_finsetSum h]

theorem avg_limit (hs : Summable fun i => ‖z i‖) (hu : ∀ i, ‖z i‖ ≤ 1) :
    Tendsto (fun n => ∑' i, avg (z i) n) atTop (𝓝 (∑' i, if z i = 1 then (1:ℂ) else 0)) := by
  refine tendsto_tsum_of_dominated_convergence hs ?_
    (Eventually.of_forall fun n i => avg_norm (hu i) n)
  intro i
  split
  · next h => rw [h]; exact avg_one
  · next h => exact avg_zero (hu i) h

end Toda.Spectral
