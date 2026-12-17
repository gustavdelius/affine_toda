import SemigroupVacuum
open Filter Topology Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Cutoff
variable {H R J : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [Fintype R] [DecidableEq R] [Fintype J]

theorem step_leading (b : Cutoff R J H) :
    Leading b.step (spectralRadius ℂ b.step).toReal := by
  obtain ⟨_,_,r,hr,hs,he,hm⟩ := transfer_vacuum b.width b.mesh_pos b.hw
    (z := fun i => b.fugacity i.2) (fun i => b.hz i.2) b.charges
  change spectralRadius ℂ b.step = ENNReal.ofReal r at hs
  rw [hs,ENNReal.toReal_ofReal hr.le]
  refine ⟨hr,he,fun z hz => ?_⟩
  by_cases h : z = 0
  · simpa [h] using hr.le
  have ht := hm z hz h
  rw [Complex.div_ofReal_re,Complex.neg_re,Complex.log_re,div_le_div_iff_of_pos_right
    b.mesh_pos,neg_le_neg_iff] at ht
  exact (Real.log_le_log_iff (norm_pos_iff.mpr h) hr).mp ht

theorem block_max [CompleteSpace H] (b : Cutoff R J H) (z : ℂ)
    (hz : z ∈ spectrum ℂ b.op) : ‖z‖ ≤ b.radius := by
  by_cases hn : z = 0
  · simpa [hn] using b.spectral_data.2.1.le
  obtain ⟨x,hx⟩ := ((b.spectral_data.1.hasEigenvalue_iff_mem_spectrum hn).mpr hz).exists_hasEigenvector
  have he : (b.scalar:ℂ) • b.embed ((b.step^(b.steps+1)) (b.project x)) = z • x :=
    hx.apply_eq_smul
  have hp : b.project x ≠ 0 := by
    intro hh
    rw [hh,map_zero,map_zero,smul_zero] at he
    exact smul_ne_zero hn hx.2 he.symm
  have hs : (b.scalar:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr b.positive.ne'
  have hw : z / (b.scalar:ℂ) ∈ spectrum ℂ (b.step^(b.steps+1)) := by
    rw [ContinuousLinearMap.spectrum_eq]
    apply Module.End.HasEigenvalue.mem_spectrum
    apply Module.End.hasEigenvalue_of_hasEigenvector (x := b.project x)
    refine ⟨Module.End.mem_eigenspace_iff.mpr ?_,hp⟩
    have h := congrArg b.project he
    rw [map_smul,b.left_inv,map_smul] at h
    change (b.step^(b.steps+1)) (b.project x) = _
    rw [div_eq_inv_mul,mul_smul,← h,inv_smul_smul₀ hs]
  rw [spectrum.map_pow_of_nonempty ⟨_,leading_mem b.step_leading⟩] at hw
  obtain ⟨w,hw,hm⟩ := hw
  change w^(b.steps+1) = z / (b.scalar:ℂ) at hm
  have h := pow_le_pow_left₀ (norm_nonneg _) (b.step_leading.2.2 _ hw) (b.steps+1)
  rw [← norm_pow,hm,norm_div,Complex.norm_real,Real.norm_eq_abs,abs_of_pos b.positive,
    div_le_iff₀ b.positive,mul_comm] at h
  exact h

end Toda.Cylinder.Cutoff
