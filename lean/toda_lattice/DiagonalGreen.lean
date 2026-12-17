import DiagonalSum
import Tightness

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ}

theorem diagonal_half (x : Site T W) {n : ℕ} (hn : n ≤ (T+1)/2) (hm : T/2 ≤ n)
    {d : ℝ} (h : 0 < d) (hc : d ≤ clearance x.2) (hd : d ≤ (T:ℝ)+1) :
    (log d - log 4 - 1)/(4*π) ≤ part x x n + 2 := by
  refine le_trans ?_ (diagonal_log x hn h hc hd)
  apply div_le_div_of_nonneg_right _ (by positivity)
  refine sub_le_sub ?_ le_rfl
  rw [← log_div h.ne' (by norm_num)]
  apply log_le_log (by positivity)
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have hh : (T:ℝ)+1 ≤ 2*((n:ℝ)+1) := by exact_mod_cast (show T+1 ≤ 2*(n+1) by omega)
  linarith [mul_le_mul_of_nonneg_right hh h.le]

/-- Lower half of (G3). The cutoff d can be any positive distance in lattice
units up to the nearer wall and the time period. -/
theorem diagonal_lower (x : Site T W) {d : ℝ} (h : 0 < d)
    (hc : d ≤ clearance x.2) (hd : d ≤ (T:ℝ)+1) :
    log d / (2*π) - (4 + (1 + log 4)/(2*π)) ≤ green T W x x := by
  have h1 := diagonal_half x (n := T/2) (by omega) le_rfl h hc hd
  have h2 := diagonal_half x (n := (T+1)/2) le_rfl (by omega) h hc hd
  have h0 : 0 ≤ kernel 0 x.2 x.2 / ((T:ℝ)+1) :=
    div_nonneg (kernel_nonneg le_rfl _ _) (by positivity)
  rw [folded]
  rw [show log d / (2*π) - (4 + (1 + log 4)/(2*π)) =
      2*((log d - log 4 - 1)/(4*π)) - 4 by ring]
  linarith

end Toda.Cylinder.Mode
