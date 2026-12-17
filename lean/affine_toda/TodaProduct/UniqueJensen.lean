module

public import Mathlib.Analysis.Complex.JensenFormula
public import Mathlib.Order.Interval.Set.Infinite

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Set Metric InnerProductSpace Real MeromorphicOn
open scoped _root_.Classical

variable {f g h : ℂ → ℂ} {w : ℂ} {R M : ℝ}

/-- In an annulus, only finitely many circles can contain zeros. -/
theorem clean_radius (b : AnalyticOnNhd ℂ g univ) (v : g 0 = 1) (r : ℝ) :
    ∃ R : ℝ, r < R ∧ ∀ z ∈ sphere (0 : ℂ) R, g z ≠ 0 := by
  have t := (b.eqOn_zero_or_eventually_ne_zero_of_preconnected isPreconnected_univ).resolve_left
    (fun e => one_ne_zero (v.symm.trans (e (mem_univ 0))))
  have s : {z | g z ≠ 0} ∈ codiscreteWithin (closedBall (0 : ℂ) (r+1)) :=
    codiscreteWithin_mono (subset_univ _) t
  have d := (isCompact_closedBall (0:ℂ) (r+1)).finite_sdiff_of_mem_codiscreteWithin s
  obtain ⟨R,hR,j⟩ := (Ioo_infinite (lt_add_one r)).exists_notMem_finite
    (d.image (fun z => dist z 0))
  refine ⟨R,hR.1,fun z hz n => j ⟨z,⟨?_,fun a => a n⟩,hz⟩⟩
  exact mem_closedBall.mpr ((mem_sphere.mp hz).le.trans hR.2.le)

/-- Jensen's formula at the origin, where g is normalized to one. -/
theorem positive_mean (b : AnalyticOnNhd ℂ g univ) (v : g 0 = 1) (p : 0 < R) :
    0 ≤ circleAverage (fun z => log ‖g z‖) 0 R := by
  have a := b.mono (subset_univ (closedBall (0:ℂ) |R|))
  rw [a.circleAverage_log_norm (by simp [v]),v,norm_one,log_one,add_zero]
  apply finsum_nonneg
  intro u
  by_cases c : u ∈ closedBall (0:ℂ) |R|
  · apply mul_nonneg (mod_cast a.divisor_nonneg ..)
    by_cases e : u = 0
    · simp [e]
    have h : 0 < ‖(0:ℂ) - u‖ := norm_pos_iff.mpr (sub_ne_zero.mpr (Ne.symm e))
    rw [← div_eq_mul_inv]
    apply log_nonneg
    rw [one_le_div h]
    simpa only [mem_closedBall,dist_eq_norm',abs_of_pos p] using c
  · simp [c]

end Toda.ProdDet
