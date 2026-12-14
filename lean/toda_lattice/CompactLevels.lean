import VacuumLimit
import Mathlib.Analysis.Complex.AbsMax
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
open Filter Topology
open scoped InnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {T : H →L[ℂ] H}

theorem compact_levels (hc : IsCompactOperator T) {δ : ℝ} (hd : 0 < δ)
    (z : ℕ → ℂ) (hi : Function.Injective z) (hz : ∀ n, δ ≤ ‖z n‖)
    (hs : ∀ n, z n ∈ spectrum ℂ T) : False := by
  have he (n : ℕ) := ((hc.hasEigenvalue_iff_mem_spectrum
    (norm_pos_iff.mp (hd.trans_le (hz n)))).mpr (hs n)).exists_hasEigenvector
  choose v hv using he
  have hl := Module.End.eigenvectors_linearIndependent' T.toLinearMap z hi v hv
  have ha (n) : T (v n) = z n • v n := (hv n).apply_eq_smul
  let Y := fun n => Submodule.span ℂ (v '' Set.Iio n)
  let _ (n : ℕ) : FiniteDimensional ℂ (Y n) :=
    FiniteDimensional.span_of_finite ℂ ((Set.finite_Iio n).image v)
  have ht (n) (w : H) (hw : w ∈ Y n) : T w ∈ Y n := by
    refine Submodule.span_induction (p := fun u _ => T u ∈ Y n) ?_ ?_ ?_ ?_ hw
    · rintro _ ⟨i,hi,rfl⟩
      rw [ha]
      exact (Y n).smul_mem _ (Submodule.subset_span ⟨i,hi,rfl⟩)
    · simp
    · intro x y _ _ hx hy
      rw [map_add]; exact (Y n).add_mem hx hy
    · intro c x _ hx
      rw [map_smul]; exact (Y n).smul_mem _ hx
  let p := fun n => (Y n).starProjection (v n)
  have hp (n) : p n ∈ Y n := (Y n).starProjection_apply_mem _
  let u := fun n => v n - p n
  have hu (n) : u n ≠ 0 := by
    intro h
    exact hl.notMem_span_image (s := Set.Iio n) (by simp : n ∉ Set.Iio n)
      ((sub_eq_zero.mp h).symm ▸ hp n)
  let x := fun n => (‖u n‖:ℂ)⁻¹ • u n
  have hx (n) : ‖x n‖ = 1 := by
    simp [x,norm_smul,hu]
  have ho (n) : x n ∈ (Y n)ᗮ :=
    (Y n)ᗮ.smul_mem _ ((Y n).sub_starProjection_mem_orthogonal _)
  have hq (n) : T (x n) - z n • x n ∈ Y n := by
    dsimp only [x,u]
    rw [map_smul,smul_comm (z n),← smul_sub,map_sub,ha,smul_sub (z n),sub_sub_sub_cancel_left]
    exact (Y n).smul_mem _ ((Y n).sub_mem ((Y n).smul_mem _ (hp n)) (ht _ _ (hp n)))
  have sep (m n : ℕ) (hmn : m < n) : δ ≤ dist (T (x n)) (T (x m)) := by
    have hm : x m ∈ Y n := by
      have hy : Y m ≤ Y n := Submodule.span_mono (Set.image_mono (Set.Iio_subset_Iio hmn.le))
      exact (Y n).smul_mem _ ((Y n).sub_mem
        (Submodule.subset_span ⟨m,hmn,rfl⟩) (hy (hp m)))
    have hh := ((Y n).mem_orthogonal' _).mp (ho n) _
      ((Y n).sub_mem (hq n) (ht n _ hm))
    rw [sub_right_comm,inner_sub_right,inner_smul_right,inner_self_eq_norm_sq_to_K,hx,
      RCLike.ofReal_one,one_pow,mul_one,sub_eq_zero] at hh
    have hb := norm_inner_le_norm (𝕜 := ℂ) (x n) (T (x n) - T (x m))
    rw [hh,hx,one_mul,← dist_eq_norm] at hb
    exact (hz n).trans hb
  obtain ⟨K,hK,hsub⟩ := hc.image_closedBall_subset_compact (f := T.toLinearMap) 1
  have hm (n : ℕ) : T (x n) ∈ K := hsub ⟨x n,by simp [Metric.mem_closedBall,hx],rfl⟩
  obtain ⟨y,_,f,hf,hy⟩ := hK.tendsto_subseq (x := fun n => T (x n)) hm
  obtain ⟨N,hN⟩ := Metric.cauchySeq_iff.mp hy.cauchySeq δ hd
  exact (sep _ _ (hf (Nat.lt_succ_self N))).not_gt (hN _ (Nat.le_succ N) _ le_rfl)

end Toda.Transfer
