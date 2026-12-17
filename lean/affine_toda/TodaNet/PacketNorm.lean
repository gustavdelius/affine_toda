module

public import TodaNet.PacketWindow
public import Mathlib.MeasureTheory.Group.Measure

/-! Translation preserves the residual norm. The central interval gives
a lower bound on the L² norm of the packet. -/
@[expose] public section
noncomputable section
namespace Toda.Packet
open Complex Filter Topology MeasureTheory Set
open scoped ContDiff

theorem translate (k R : ℝ) {f : ℝ → ℂ} (h : MemLp f 2 volume) :
    ∃ v : MemLp (window k R f) 2 volume, ‖v.toLp _‖ ≤ 2 * ‖h.toLp f‖ := by
  have p : MeasurePreserving (fun x : ℝ => x-R) volume volume :=
    measurePreserving_sub_right volume R
  have t := h.comp_measurePreserving p
  have n : ‖t.toLp _‖ = ‖h.toLp f‖ := by
    rw [Lp.norm_toLp,Lp.norm_toLp,eLpNorm_comp_measurePreserving h.aestronglyMeasurable p]
  refine ⟨h.sub (t.const_smul (phase k R)),?_⟩
  change ‖h.toLp f - phase k R • t.toLp _‖ ≤ _
  refine (norm_sub_le _ _).trans ?_
  rw [norm_smul,n,phase_norm,one_mul,two_mul]

theorem lower (k L : ℝ) (h : MemLp (window k (L^2+1) (step k)) 2 volume) :
    L ≤ ‖h.toLp _‖ := by
  let s := Icc (1:ℝ) (L^2+1)
  have ms : MeasurableSet s := measurableSet_Icc
  have hs : volume s ≠ ⊤ := isCompact_Icc.measure_lt_top.ne
  apply le_trans (b := ‖indicatorConstLp 2 ms hs (1:ℝ)‖)
  · rw [norm_indicatorConstLp (by norm_num) (by norm_num),norm_one,one_mul]
    unfold s
    rw [Real.volume_real_Icc_of_le (by nlinarith),add_sub_cancel_right]
    rw [show (2:ENNReal).toReal = 2 by norm_num]
    rw [← Real.sqrt_eq_rpow,Real.sqrt_sq_eq_abs]
    exact le_abs_self L
  · apply Lp.norm_le_norm_of_ae_le
    filter_upwards [indicatorConstLp_coeFn (p := 2) (hs := ms) (hμs := hs) (c := (1:ℝ)),
      h.coeFn_toLp] with x a b
    rw [a,b]
    by_cases hx : x ∈ s
    · rw [indicator_of_mem hx,norm_one,plateau _ _ hx]
    · rw [indicator_of_notMem hx,norm_zero]
      exact norm_nonneg _

end Toda.Packet
