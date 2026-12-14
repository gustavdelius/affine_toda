import Cesaro

open Filter Topology Finset
noncomputable section
set_option autoImplicit false
namespace Toda.Spectral
variable {I : Type} {z : I → ℂ}

theorem rotate_sum (hs : Summable fun i => ‖z i‖) (hu : ∀ i, ‖z i‖ ≤ 1)
    (ht : ∀ j : ℕ, ∃ r : ℝ, 0 ≤ r ∧ (∑' i, z i ^ (j+1)) = (r:ℂ))
    {w : ℂ} (hw : ‖w‖ = 1) (n : ℕ) :
    ‖∑' i, avg (z i / w) n‖ ≤ ‖∑' i, avg (z i) n‖ := by
  have he (i) : ‖z i / w‖ = ‖z i‖ := by rw [norm_div, hw, div_one]
  have hr : Summable fun i => ‖z i / w‖ := by simp_rw [he]; exact hs
  rw [avg_tsum (z := fun i => z i / w) hr (fun i => (he i).trans_le (hu i)), avg_tsum hs hu,
    norm_div, norm_div]
  apply div_le_div_of_nonneg_right _ (norm_nonneg _)
  choose r hn ht' using ht
  refine (norm_sum_le _ _).trans ?_
  simp_rw [ht']
  rw [← Complex.ofReal_sum, Complex.norm_real, Real.norm_eq_abs,
    abs_of_nonneg (sum_nonneg fun j _ => hn j)]
  apply sum_le_sum
  intro j _
  simp_rw [div_pow, div_eq_mul_inv]
  rw [Summable.tsum_mul_right _ (summable_power hs hu j), ht', norm_mul, norm_inv,
    norm_pow, hw, one_pow, inv_one, mul_one, Complex.norm_real, Real.norm_eq_abs,
    abs_of_nonneg (hn j)]

theorem unit_present (hs : Summable fun i => ‖z i‖) (hu : ∀ i, ‖z i‖ ≤ 1)
    (ht : ∀ j : ℕ, ∃ r : ℝ, 0 ≤ r ∧ (∑' i, z i ^ (j+1)) = (r:ℂ))
    (i₀ : I) (hw : ‖z i₀‖ = 1) : ∃ i, z i = 1 := by
  by_contra! hn
  have h := avg_limit hs hu
  simp only [hn, ↓reduceIte, tsum_zero] at h
  let y := fun i => z i / z i₀
  have h0 : z i₀ ≠ 0 := norm_ne_zero_iff.mp (by rw [hw]; norm_num)
  have he (i) : ‖y i‖ = ‖z i‖ := by unfold y; rw [norm_div, hw, div_one]
  have hy : Summable fun i => ‖y i‖ := by simp_rw [he]; exact hs
  have hl := avg_limit hy (fun i => (he i).trans_le (hu i))
  have hz : Tendsto (fun n => ∑' i, avg (y i) n) atTop (𝓝 0) :=
    squeeze_zero_norm (rotate_sum hs hu ht hw) (tendsto_zero_iff_norm_tendsto_zero.mp h)
  let b := fun i => if y i = 1 then (1:ℝ) else 0
  have hb : Summable b := by
    apply Summable.of_norm_bounded hy
    intro i
    unfold b
    split
    · next h => rw [h, norm_one, norm_one]
    · simp
  have hk : (∑' i, b i) = 0 := by
    apply Complex.ofReal_injective
    rw [Complex.ofReal_tsum, Complex.ofReal_zero]
    simpa only [b, apply_ite Complex.ofReal, Complex.ofReal_one, Complex.ofReal_zero] using
      tendsto_nhds_unique hl hz
  have hp := hb.le_tsum i₀ (fun i _ => by unfold b; split <;> norm_num)
  have hy0 : y i₀ = 1 := div_self h0
  rw [hk] at hp
  norm_num [b,hy0] at hp

end Toda.Spectral
