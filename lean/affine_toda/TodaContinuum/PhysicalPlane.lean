module

public import TodaResolvent.RegularSolve

/-! The decoupled mode is orthogonal to the reconstructed channel and
is annihilated on both sides by the cyclic matrix. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Toda.Probe Complex Filter Topology
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

theorem root_sum (j : ZMod h) : ∑ l, Probe.root j l = 0 := by
  simp [Probe.root,Finset.sum_sub_distrib,eq_sub_iff_add_eq]

theorem row_sum (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) (i : ZMod h) :
    ∑ j, Regular.matrix m a ξ x i j = 0 := by
  unfold Regular.matrix V
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum,root_sum,mul_zero,Finset.sum_const_zero]

theorem col_sum (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) (j : ZMod h) :
    ∑ i, Regular.matrix m a ξ x i j = 0 := by
  apply Eq.trans _ (row_sum m a ξ x j)
  exact Finset.sum_congr rfl fun i _ => symmetric m (single m a ξ) x i j

theorem reconstruct_sum (v : Profile h) (x : ℝ) :
    ∑ j, reconstruct v j x = 0 := by
  simp only [reconstruct,Pi.sub_apply,Finset.sum_sub_distrib,sub_eq_zero]
  simp only [sub_eq_add_neg]
  exact (Equiv.sum_comp (Equiv.addRight (-1 : ZMod h)) (fun i => v i x)).symm

end Toda.Physical
