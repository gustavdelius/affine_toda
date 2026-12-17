import HeatLogs
open Filter Topology Real Toda.NN Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ}

def images (d s : ℝ) :=
  (exp (-(d*(1-s))) + exp (-(d*(1+s)))) / (1-exp (-d))

def waveImage (L w d c s x y : ℝ) :=
  sin (w*x) * sin (w*y) / (L*c) * images d s

def capImage (L : ℝ) (j : ℕ) := 2 * exp (-(1/L/2))^(j+1) / (1-exp (-(1/L)))

theorem cap_summable (hL : 0 < L) : Summable (capImage L) := by
  have hp := exp_pos (-(1/L/2))
  have hu := exp_lt_one_iff.mpr (neg_neg_of_pos (half_pos (one_div_pos.mpr hL)))
  unfold capImage
  simp_rw [pow_succ]
  exact (((summable_geometric_of_lt_one hp.le hu).mul_right _).mul_left _).div_const _

theorem image_bounds {s d : ℝ} {j : ℕ} (hL : 0 < L) (hs : 0 ≤ s) (ht : s ≤ 1/2)
    (hd : ((j:ℝ)+1)/L ≤ d) : 0 ≤ images d s ∧ images d s ≤ capImage L j := by
  have hp : 0 < 1/L := one_div_pos.mpr hL
  have he : 1/L ≤ d := (div_le_div_of_nonneg_right (by simp) hL.le).trans hd
  have hz := sub_pos.mpr (exp_lt_one_iff.mpr (neg_neg_of_pos hp))
  have ha := exp_le_exp.mpr (neg_le_neg he)
  have hb : 0 < 1-exp (-d) := by linarith
  have h (u : ℝ) (hu : 1/2 ≤ u) : exp (-(d*u)) ≤ exp (-(1/L/2))^(j+1) := by
    rw [← exp_nat_mul,Nat.cast_succ,exp_le_exp]
    have hv := mul_le_mul hd hu (by norm_num) (hp.le.trans he)
    exact (neg_le_neg hv).trans_eq (by ring)
  unfold images capImage
  refine ⟨by positivity,div_le_div₀ (by positivity) ?_ hz (by linarith)⟩
  rw [two_mul]
  exact add_le_add (h (1-s) (by linarith)) (h (1+s) (by linarith))

theorem wave_bound {s d c : ℝ} {j : ℕ} (hL : 0 < L) (hs : 0 ≤ s) (ht : s ≤ 1/2)
    (hd : ((j:ℝ)+1)/L ≤ d) (hc : d ≤ c) (w x y : ℝ) :
    ‖waveImage L w d c s x y‖ ≤ capImage L j := by
  obtain ⟨ha,hb⟩ := image_bounds hL hs ht hd
  have hu : 1 ≤ L*c := by
    rw [mul_comm]
    exact (div_le_iff₀ hL).mp ((div_le_div_of_nonneg_right (by simp) hL.le).trans (hd.trans hc))
  rw [waveImage,norm_mul,norm_div,norm_mul,Real.norm_eq_abs (images _ _),abs_of_nonneg ha,
    Real.norm_eq_abs (L*c),abs_of_pos (zero_lt_one.trans_le hu)]
  refine (mul_le_of_le_one_left ha ((div_le_one (zero_lt_one.trans_le hu)).mpr ?_)).trans hb
  rw [Real.norm_eq_abs,Real.norm_eq_abs]
  exact (mul_le_of_le_one_left (abs_nonneg _) (abs_sin_le_one _)).trans
    ((abs_sin_le_one _).trans hu)

def latticeImage (m : Mesh 1 L) (s x y : ℝ) (j : ℕ) :=
  if h : j < m.W+1 then
    let w := rate (W := m.W) ⟨j,h⟩
    waveImage L (frequency L j) (w/m.a) (sinh w/m.a) s x y
  else 0

theorem latticeImage_bound (hL : 0 < L) (m : Mesh 1 L) {s : ℝ} (hs : 0 ≤ s)
    (ht : s ≤ 1/2) (x y : ℝ) (j : ℕ) :
    ‖latticeImage m s x y j‖ ≤ capImage L j := by
  rw [latticeImage]
  split
  · rename_i h
    let p : Fin (m.W+1) := ⟨j,h⟩
    have hp : 0 < rate p := eta_pos (gap_pos p)
    exact wave_bound hL hs ht ((le_div_iff₀ m.pos).mpr (scaled m.pos m.space p).1)
      (div_le_div_of_nonneg_right (self_le_sinh_iff.mpr hp.le) m.pos.le) _ _ _
  · rw [norm_zero]
    exact le_trans (norm_nonneg _) (wave_bound (j := j) hL hs ht le_rfl le_rfl 0 x y)

end Toda.Cylinder.Sine
