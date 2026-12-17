import FreeContinuity
open Filter Topology Real Toda.NN Toda.Transfer Toda.OS Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ}

def frequency (L : ℝ) (j : ℕ) := ((j:ℝ)+1) * π / L

theorem rate_eq (m : Mesh 1 L) (j : Fin (m.W+1)) :
    rate j = dispersion (frequency L j.val) m.a := by
  have ha := m.pos
  have hl : width m.W * m.a = L := m.space
  rw [rate,eta,gap,mul_div_cancel_left₀ _ two_ne_zero,theta,dispersion,frequency,coord]
  have hh (x w a y : ℝ) (hy : w*a = y) (ha : 0 < a) : x/y*a = x/w := by
    subst y
    rw [div_mul_eq_div_div,div_mul_cancel₀ _ ha.ne']
  rw [hh _ _ _ _ hl ha]

def termLog (m : Mesh 1 L) (j : ℕ) :=
  if h : j < m.W+1 then log (1 - decay (W := m.W) ⟨j,h⟩ ^ (m.T+1)) else 0

theorem log_sum (m : Mesh 1 L) :
    ∑' j, termLog m j = ∑ j : Fin (m.W+1), log (1 - decay j ^ (m.T+1)) := by
  rw [tsum_eq_sum (s := Finset.range (m.W+1)) (fun j hj => by
    rw [termLog,dite_eq_right (mt Finset.mem_range.mpr hj)]),← Fin.sum_univ_eq_sum_range]
  exact Finset.sum_congr rfl fun j _ => by rw [termLog,dite_eq_left j.isLt]

theorem log_control (m : Mesh 1 L) {q : ℝ} (hq : q = exp (-(1/L))) (hu : q < 1)
    (j : ℕ) : ‖termLog m j‖ ≤ q^(j+1)/(1-q) := by
  have hp : 0 < q := by rw [hq]; exact exp_pos _
  have hd := sub_pos.mpr hu
  rw [termLog]
  split
  · rename_i h
    let k : Fin (m.W+1) := ⟨j,h⟩
    have hb : decay k ^ (m.T+1) ≤ q ^ (j+1) := by
      have he := rate_majorant (k := m.T+1) m.pos m.space k
      rw [Nat.cast_succ,m.time,← hq] at he
      exact he
    have hx : 0 ≤ decay k ^ (m.T+1) := pow_nonneg (decay_pos k).le _
    have hl := hb.trans (pow_le_of_le_one hp.le hu.le (Nat.succ_ne_zero _))
    have ha := sub_pos.mpr (hl.trans_lt hu)
    rw [Real.norm_eq_abs,abs_of_nonpos (log_nonpos ha.le (sub_le_self _ hx)),
      ← log_inv]
    exact ((log_le_iff_le_exp (inv_pos.mpr ha)).mpr (geometric_factor hu hx hl)).trans
      (div_le_div_of_nonneg_right hb hd.le)
  · rw [norm_zero]; positivity

namespace Schedule
variable (b : Schedule L)

theorem mode_limit (j : ℕ) :
    Tendsto (fun i => dispersion (frequency L j) (dt (b.t i)) / dt (b.t i))
      atTop (𝓝 (frequency L j)) :=
  (dispersion_limits _).1.comp (tendsto_nhdsWithin_iff.mpr
    ⟨(b.rows Unit).small,Eventually.of_forall fun i => dt_pos (b.t i)⟩)

set_option maxHeartbeats 500000 in
theorem term_limit (j : ℕ) :
    Tendsto (fun i => termLog ((b.rows Unit).m i) j) atTop
      (𝓝 (log (1-exp (-frequency L j)))) := by
  have hp : 0 < frequency L j := by have := b.length; unfold frequency; positivity
  have hu := sub_pos.mpr (exp_lt_one_iff.mpr (neg_neg_of_pos hp))
  refine (((b.mode_limit j).neg.rexp.const_sub 1).log hu.ne').congr' ?_
  filter_upwards [b.wide j] with i hi
  let m := (b.rows Unit).m i
  have he : j < m.W+1 := Nat.lt_succ_of_le hi
  have ht : ((m.T:ℝ)+1) * m.a = 1 := m.time
  have ha := m.pos
  change log (1-exp (-(dispersion (frequency L j) m.a / m.a))) = termLog m j
  rw [termLog,dite_eq_left he,decay,rate_eq m,← exp_nat_mul,Nat.cast_succ]
  congr 3
  change -(dispersion (frequency L j) m.a / m.a) = ((m.T:ℝ)+1)* -dispersion (frequency L j) m.a
  rw [mul_neg,neg_inj,div_eq_iff ha.ne',mul_right_comm,ht,one_mul]

def logProduct (L : ℝ) := ∑' j, log (1-exp (-frequency L j))

theorem logs_limit :
    Tendsto (fun i => ∑' j, termLog ((b.rows Unit).m i) j) atTop (𝓝 (logProduct L)) := by
  let q := exp (-(1/L))
  have hp : 0 < q := exp_pos _
  have hu : q < 1 := exp_lt_one_iff.mpr (neg_neg_of_pos (one_div_pos.mpr b.length))
  have hs : Summable (fun j : ℕ => q^(j+1)/(1-q)) := by
    simp_rw [pow_succ]
    exact ((summable_geometric_of_lt_one hp.le hu).mul_right q).div_const _
  exact tendsto_tsum_of_dominated_convergence hs b.term_limit
    (Eventually.of_forall fun i j => log_control _ rfl hu j)

end Schedule
end Toda.Cylinder.Sine
