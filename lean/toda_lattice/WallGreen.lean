import WallModes

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ} {a P L : ℝ}

theorem low_wall (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    {d : ℝ} (hd : 0 < d) (n : ℕ) (hn : n ≤ (T+1)/2) (hl : (n:ℝ) ≤ P/d) :
    part x y n ≤ 2 + (1 + log (max 1 (min (wall a x) (wall a y)/d))) / (4*π) := by
  let b := min (wall a x) (wall a y)
  let m := ⌊P/b⌋₊
  have hb : 0 < b := lt_min (wall_pos ha x) (wall_pos ha y)
  have hp : 0 < P := by rw [← ht]; positivity
  have hm : (m:ℝ) ≤ P/b := Nat.floor_le (by positivity)
  by_cases h : n ≤ m
  · have he := wall_sum ha ht x y n ((Nat.cast_le.mpr h).trans hm)
    have := log_nonneg (le_max_left 1 (b/d))
    exact he.trans (le_add_of_le_of_nonneg (by norm_num) (div_nonneg
      (add_nonneg zero_le_one this) (by positivity)))
  have hnm : m < n := by omega
  have hnp : 0 < n := by omega
  have h1 : P/b < (m:ℝ)+1 := Nat.lt_floor_add_one _
  have hh : (n:ℝ)/(m+1) ≤ b/d := by
    rw [div_le_div_iff₀ (by positivity) hd]
    linarith [(div_lt_iff₀ hb).mp h1,(le_div_iff₀ hd).mp hl]
  have h2 := Real.log_le_log (by positivity) (hh.trans (le_max_right 1 _))
  refine (band x y hnm hn).trans ?_
  have he := wall_sum ha ht x y m hm
  have h3 := div_le_div_of_nonneg_right (add_le_add_right h2 1) (by positivity : 0 ≤ 4*π)
  unfold b at *
  linarith

theorem part_wall (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (n : ℕ) (hn : n ≤ (T+1)/2) :
    part x y n ≤ 4 + (1 + log (max 1 (min (wall a x) (wall a y) /
      max (periodicDist a x y) a))) / (4*π) := by
  let d := max (periodicDist a x y) a
  let l := ⌊P/d⌋₊
  have hd : 0 < d := ha.trans_le (le_max_right _ _)
  have hp : 0 < P := by rw [← ht]; positivity
  have hl : (l:ℝ) ≤ P/d := Nat.floor_le (by positivity)
  by_cases he : n ≤ l
  · exact (low_wall ha ht x y hd n hn ((Nat.cast_le.mpr he).trans hl)).trans
      (add_le_add_left (by norm_num : (2:ℝ) ≤ 4) _)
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
  have hb : 2*P / ((l:ℝ)+1) ≤ d*2 := (div_le_iff₀ (by positivity)).mpr (by linarith)
  have hh := le_of_mul_le_mul_left (htail.trans hb) hd
  have hlow := low_wall ha ht x y hd l (hlt.le.trans hn) hl
  have hadd : part x y n = part x y l + ∑ k ∈ Ico (l+1) (n+1), term k y x / ((T:ℝ)+1) := by
    unfold part
    exact (sum_Ico_consecutive _ (by omega) (by omega)).symm
  rw [hadd]
  unfold d at hlow
  linarith [(abs_le.mp hh).2]

theorem wall_bound (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) :
    green T W x y ≤
      log (max 1 (min (wall a x) (wall a y) / max (periodicDist a x y) a)) / (2*π)
        + (L/P + 8 + 1/(2*π)) := by
  have hzero : kernel 0 x.2 y.2 / ((T:ℝ)+1) ≤ L/P := by
    refine (div_le_div_of_nonneg_right (zero_bound x.2 y.2) (by positivity)).trans_eq ?_
    rw [width, ← hw, ← ht, mul_div_mul_right _ _ ha.ne']
  rw [folded]
  have h1 := part_wall ha ht x y (T/2) (by omega)
  have h2 := part_wall ha ht x y ((T+1)/2) le_rfl
  refine (add_le_add (add_le_add hzero h1) h2).trans_eq ?_
  ring

end Toda.Cylinder.Mode
