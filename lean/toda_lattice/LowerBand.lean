import LowDifference

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P b d : ℝ}

theorem low_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (hb : 0 < b) (hx : b ≤ wall a x) (hp : b ≤ P)
    (hd : 0 < d) (n : ℕ) (hn : n ≤ (T+1)/2)
    (hl : (n:ℝ)*periodicDist a x y ≤ P) (hu : P ≤ 2*((n:ℝ)+1)*d) :
    (log (b/d) - log 4 - 1)/(4*π) ≤ part x y n + (3+π/4) := by
  have hc : b/a ≤ clearance x.2 := (div_le_iff₀ ha).mpr hx
  have he : b/a ≤ (T:ℝ)+1 := (div_le_iff₀ ha).mpr (hp.trans_eq ht.symm)
  have hh : b/d/4 ≤ ((n+1)*(b/a))/(2*((T:ℝ)+1)) := by
    rw [← ht] at hu
    field_simp
    linarith
  have hlog := log_le_log (by positivity) hh
  rw [log_div (by positivity) (by positivity)] at hlog
  refine (div_le_div_of_nonneg_right (sub_le_sub hlog (le_refl (1:ℝ))) (by positivity : 0 ≤ 4*π)).trans ?_
  linarith [low_error ha ht x y n hn hl, diagonal_log x hn (div_pos hb ha) hc he]

theorem part_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (hb : 0 < b) (hx : b ≤ wall a x) (hp : b ≤ P)
    (n : ℕ) (hn : n ≤ (T+1)/2) (hm : T/2 ≤ n) :
    (log (b/max (periodicDist a x y) a) - log 4 - 1)/(4*π) ≤ part x y n + (5+π/4) := by
  let d := max (periodicDist a x y) a
  let l := ⌊P/d⌋₊
  have hd : 0 < d := ha.trans_le (le_max_right _ _)
  have hP : 0 < P := hb.trans_le hp
  have hl : (l:ℝ)*d ≤ P := (le_div_iff₀ hd).mp (Nat.floor_le (by positivity))
  by_cases he : n ≤ l
  · have hlow : (n:ℝ)*periodicDist a x y ≤ P := (mul_le_mul (Nat.cast_le.mpr he)
      (le_max_left _ _) dist_nonneg (by positivity)).trans hl
    have hh : (T:ℝ)+1 ≤ 2*((n:ℝ)+1) := by exact_mod_cast (show T+1 ≤ 2*(n+1) by omega)
    have hu : P ≤ 2*((n:ℝ)+1)*d := ht.symm.trans_le
      (mul_le_mul hh (le_max_right _ _) ha.le (by positivity))
    exact (low_lower ha ht x y hb hx hp hd n hn hlow hu).trans (by linarith)
  have hlt : l < n := Nat.lt_of_not_ge he
  have hcut : P < ((l:ℝ)+1)*d := (div_lt_iff₀ hd).mp (Nat.lt_floor_add_one (P/d))
  have hsep : d = periodicDist a x y := by
    apply max_eq_left
    by_contra! h
    rw [show d = a from max_eq_right h.le] at hcut
    have hm : (l:ℝ) + 1 ≤ T+1 := by exact_mod_cast (show l+1 ≤ T+1 by omega)
    linarith [mul_le_mul_of_nonneg_right hm ha.le]
  have htail := metric_tail ha x y (by omega : 0 < l+1) (by omega : l+1 < n+1) (by omega)
  rw [ht, Nat.cast_succ, ← hsep] at htail
  have h2 : 2*P / ((l:ℝ)+1) ≤ d*2 := (div_le_iff₀ (by positivity)).mpr (by linarith)
  have hh := le_of_mul_le_mul_left (htail.trans h2) hd
  have hlow := low_lower ha ht x y hb hx hp hd l (hlt.le.trans hn)
    (by rwa [← hsep]) (by linarith)
  have hadd : part x y n = part x y l + ∑ k ∈ Ico (l+1) (n+1), term k y x / ((T:ℝ)+1) := by
    unfold part
    exact (sum_Ico_consecutive _ (by omega) (by omega)).symm
  rw [hadd]
  unfold d at hlow
  linarith [(abs_le.mp hh).1]

end Toda.Cylinder.Mode
