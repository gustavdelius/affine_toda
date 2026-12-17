module

public import TodaResolvent.RegularData

/-! The physical branch decays and is differentiable away from the channel cut. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Complex
variable {h : ℕ} {m : ℝ} {b : ZMod h} {z : ℂ}

theorem rate_pos (s : (particleMass m b : ℂ)^2 - z ∈ slitPlane) :
    0 < (Regular.rate m b z).re := by
  rw [Regular.rate,Folded.kappa,Complex.sqrt,cpow_inv_two_re]
  refine Real.sqrt_pos.mpr (div_pos ?_ (by norm_num))
  rcases mem_slitPlane_iff.mp s with r | i
  · exact add_pos_of_nonneg_of_pos (norm_nonneg _) r
  · linarith [(abs_lt.mp (abs_re_lt_norm.mpr i)).1]

theorem rate_diff (s : (particleMass m b : ℂ)^2 - z ∈ slitPlane) :
    DifferentiableAt ℂ (Regular.rate m b) z := by
  have d : DifferentiableAt ℂ (fun x : ℂ => (particleMass m b : ℂ)^2 - x) z :=
    (differentiableAt_const _).sub differentiableAt_id
  exact (Complex.differentiableAt_sqrt s).comp z d

end Toda.Physical
