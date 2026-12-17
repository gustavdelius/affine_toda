import Minimum
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

def errorCost (P L b D : ℝ) :=
  |log (2*P+L)/(2*π) + (L/P+4+1/(2*π))| + |log (b/D)/(2*π) - lowerCost|

theorem uniform_green (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (u v : Site T W) {b D r : ℝ} (hb : 0 < b) (hp : b ≤ P) (hd : 0 < D) (hr : 0 < r)
    (hu : b ≤ wall a u) (hl : r ≤ max (periodicDist a u v) a)
    (hh : max (periodicDist a u v) a ≤ D*r) :
    |green T W u v - log (1/r)/(2*π)| ≤ errorCost P L b D := by
  have hP := hb.trans_le hp
  have hL : 0 < L := by rw [← hw]; positivity
  have hmax := hr.trans_le hl
  have up := (log_bound ha ht hw u v).trans
    (add_le_add_left (div_le_div_of_nonneg_right
      (log_le_log (by positivity) (div_le_div_of_nonneg_left (by positivity) hr hl))
      (by positivity)) _)
  have he : log (b/D*(1/r))/(2*π) - lowerCost ≤ green T W u v := by
    refine le_trans ?_ (wall_lower ha ht u v hu hp)
    refine sub_le_sub ?_ le_rfl
    apply div_le_div_of_nonneg_right _ (by positivity)
    apply log_le_log (by positivity)
    rw [div_mul_div_comm,mul_one]
    exact (div_le_div_of_nonneg_left hb.le hmax hh).trans (le_max_right _ _)
  rw [log_mul (by positivity) (by positivity),add_div] at he
  rw [show (2*P+L)/r = (2*P+L)*(1/r) by ring,log_mul (by positivity) (by positivity),add_div] at up
  unfold errorCost
  rw [abs_le]
  constructor
  · linarith [abs_nonneg (log (2*P+L)/(2*π) + (L/P+4+1/(2*π))),
      neg_le_abs (log (b/D)/(2*π) - lowerCost)]
  linarith [le_abs_self (log (2*P+L)/(2*π) + (L/P+4+1/(2*π))),
      abs_nonneg (log (b/D)/(2*π) - lowerCost)]

end Toda.Cluster.Shell
