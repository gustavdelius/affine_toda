import MetricTail

open Finset Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ} {a P L : ℝ}

theorem diameter (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) : max (periodicDist a x y) a ≤ 2*P+L := by
  have hp : a ≤ P := by rw [← ht]; nlinarith [Nat.cast_nonneg (α := ℝ) T]
  have hl : 0 < L := by rw [← hw]; positivity
  have hh : |coord x.2 - coord y.2| ≤ (W:ℝ)+2 := by
    change _ ≤ width W
    rw [abs_le]
    constructor <;> linarith [coord_pos x.2, coord_pos y.2, coord_lt x.2, coord_lt y.2]
  apply max_le _ (by linarith)
  refine (distance_bound ha x y).trans ?_
  rw [ht]
  linarith [mul_le_mul_of_nonneg_left hh ha.le,
    mul_le_of_le_one_right (show 0 ≤ P/2 by linarith) (abs_sin_le_one (phase x.1 y.1/2))]

theorem part_singular (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (n : ℕ) (hn : n ≤ (T+1)/2) :
    part x y n ≤ (1 + log ((2*P+L) / max (periodicDist a x y) a))/(4*π) + 2 := by
  let d := max (periodicDist a x y) a
  let A := (2*P+L) / d
  let l := ⌊A⌋₊
  have hd : 0 < d := ha.trans_le (le_max_right _ _)
  have hA : 1 ≤ A := (one_le_div hd).mpr (diameter ha ht hw x y)
  by_cases he : n ≤ l
  · have hle : (n:ℝ) ≤ A := (Nat.cast_le.mpr he).trans (Nat.floor_le (by linarith))
    exact (low_sum x y hn hA hle).trans (add_le_add_right (by norm_num : (1:ℝ) ≤ 2) _)
  have hlt : l < n := Nat.lt_of_not_ge he
  have hcut : 2*P+L < ((l:ℝ)+1)*d := (div_lt_iff₀ hd).mp (Nat.lt_floor_add_one A)
  have hl : 0 < L := by rw [← hw]; positivity
  have hsep : d = periodicDist a x y := by
    apply max_eq_left
    by_contra! h
    rw [show d = a from max_eq_right h.le] at hcut
    have hm : (l:ℝ) + 1 ≤ T+1 := by exact_mod_cast (show l+1 ≤ T+1 by omega)
    nlinarith [mul_le_mul_of_nonneg_right hm ha.le, show 0 < P by rw [← ht]; positivity]
  have htail := metric_tail ha x y (by omega : 0 < l+1) (by omega : l+1 < n+1) (by omega)
  rw [ht, Nat.cast_succ, ← hsep] at htail
  have hb : 2*P / ((l:ℝ)+1) ≤ d := (div_le_iff₀ (by positivity)).mpr (by linarith)
  have hh := le_of_mul_le_mul_left ((htail.trans hb).trans_eq (mul_one d).symm) hd
  have hlow := low_sum x y (hlt.le.trans hn) hA (Nat.floor_le (by linarith : 0 ≤ A))
  change part x y n ≤ (1 + log A)/(4*π) + 2
  have hadd : part x y n = part x y l + ∑ k ∈ Ico (l+1) (n+1), term k y x / ((T:ℝ)+1) := by
    unfold part
    exact (sum_Ico_consecutive _ (by omega) (by omega)).symm
  rw [hadd]
  linarith [(abs_le.mp hh).2]

/-- Uniform (G1) on the periodic Dirichlet cylinder. -/
theorem log_bound (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L) :
    LogBound T W a (2*P+L) (L/P + 4 + 1/(2*π)) := by
  intro x y
  have hzero : kernel 0 x.2 y.2 / ((T:ℝ)+1) ≤ L/P := by
    refine (div_le_div_of_nonneg_right (zero_bound x.2 y.2) (by positivity)).trans_eq ?_
    rw [width, ← hw, ← ht, mul_div_mul_right _ _ ha.ne']
  rw [folded]
  have h1 := part_singular ha ht hw x y (T/2) (by omega)
  have h2 := part_singular ha ht hw x y ((T+1)/2) le_rfl
  refine (add_le_add (add_le_add hzero h1) h2).trans_eq ?_
  ring

end Toda.Cylinder.Mode
