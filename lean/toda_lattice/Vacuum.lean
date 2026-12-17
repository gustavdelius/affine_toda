import Peripheral

open Filter Topology Finset
noncomputable section
set_option autoImplicit false
namespace Toda.Spectral
variable {I : Type} {z : I → ℂ}

theorem max_norm (hs : Summable fun i => ‖z i‖) (hn : ∃ i, z i ≠ 0) :
    ∃ i, 0 < ‖z i‖ ∧ ∀ j, ‖z j‖ ≤ ‖z i‖ := by
  classical
  obtain ⟨i,hi⟩ := hn
  have hp := norm_pos_iff.mpr hi
  have hf : {j | ‖z i‖ ≤ ‖z j‖}.Finite := by
    have h := hs.tendsto_cofinite_zero.eventually (gt_mem_nhds hp)
    simpa only [Set.compl_ofPred, not_lt] using mem_cofinite.mp h
  have hm : i ∈ hf.toFinset := hf.mem_toFinset.mpr (show ‖z i‖ ≤ ‖z i‖ from le_rfl)
  obtain ⟨j,hj,h⟩ := exists_max_image hf.toFinset (fun k => ‖z k‖) ⟨i,hm⟩
  refine ⟨j,hp.trans_le (h i hm), fun k => ?_⟩
  rcases le_total ‖z k‖ ‖z i‖ with he | he
  · exact he.trans (h i hm)
  · exact h k (hf.mem_toFinset.mpr he)

/-- Enumerate eigenvalues with multiplicity. Positive power sums and
absolute summability force a positive real eigenvalue of maximal modulus. -/
theorem positive_radius (hs : Summable fun i => ‖z i‖)
    (ht : ∀ j : ℕ, ∃ r : ℝ, 0 < r ∧ (∑' i, z i ^ (j+1)) = (r:ℂ)) :
    ∃ ρ : ℝ, 0 < ρ ∧ (∃ i, z i = (ρ:ℂ)) ∧ ∀ i, ‖z i‖ ≤ ρ := by
  have hn : ∃ i, z i ≠ 0 := by
    by_contra! h
    obtain ⟨r,hr,he⟩ := ht 0
    simp [h] at he
    exact hr.ne' (Complex.ofReal_eq_zero.mp he.symm)
  obtain ⟨k,hk,hu⟩ := max_norm hs hn
  let ρ := ‖z k‖
  let y := fun i => z i / (ρ:ℂ)
  have he (i) : ‖y i‖ = ‖z i‖ / ρ := by
    unfold y
    rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hk]
  have hy : Summable fun i => ‖y i‖ := by simp_rw [he]; exact hs.div_const ρ
  have ht' (j : ℕ) : ∃ r : ℝ, 0 ≤ r ∧ (∑' i, y i ^ (j+1)) = (r:ℂ) := by
    obtain ⟨r,hr,h⟩ := ht j
    have : 0 < ρ := hk
    refine ⟨r / ρ ^ (j+1), by positivity, ?_⟩
    simp only [y, div_pow, tsum_div_const, h, Complex.ofReal_div, Complex.ofReal_pow]
  obtain ⟨i,hi⟩ := unit_present hy (fun i => (he i).trans_le ((div_le_one hk).mpr (hu i)))
    ht' k ((he k).trans (div_self hk.ne'))
  exact ⟨ρ,hk,⟨i,(div_eq_one_iff_eq (Complex.ofReal_ne_zero.mpr hk.ne')).mp hi⟩,hu⟩

theorem vacuum_energy {a : ℝ} (ha : 0 < a) (hs : Summable fun i => ‖z i‖)
    (ht : ∀ j : ℕ, ∃ r : ℝ, 0 < r ∧ (∑' i, z i ^ (j+1)) = (r:ℂ)) :
    ∃ ρ : ℝ, 0 < ρ ∧ (∃ i, z i = (ρ:ℂ)) ∧ (∀ i, ‖z i‖ ≤ ρ) ∧
      ∀ i, z i ≠ 0 → -Real.log ρ / a ≤ (-Complex.log (z i) / (a:ℂ)).re := by
  obtain ⟨ρ,hρ,h,hb⟩ := positive_radius hs ht
  refine ⟨ρ,hρ,h,hb,fun i hi => ?_⟩
  rw [Complex.div_ofReal_re, Complex.neg_re, Complex.log_re]
  exact div_le_div_of_nonneg_right (neg_le_neg (Real.log_le_log (norm_pos_iff.mpr hi) (hb i))) ha.le

end Toda.Spectral
