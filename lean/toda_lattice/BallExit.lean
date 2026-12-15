import OffDiagonal

open Real Finset Toda.Newton Matrix
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a r : ℝ}

def disc (a : ℝ) (x : Site T W) (r : ℝ) :=
  univ.filter (fun y => 0 < r ∧ periodicDist a x y ≤ r)

def law (a : ℝ) (x : Site T W) (r : ℝ) := mu (laplacian T W) (disc a x r) x

theorem wall_lipschitz (ha : 0 < a) (x y : Site T W) :
    wall a x ≤ wall a y + periodicDist a x y := by
  have hd : |coord x.2 - coord y.2| * a ≤ periodicDist a x y := by
    rw [periodicDist, WithLp.prod_dist_eq_of_L2, show |coord x.2 - coord y.2| * a =
      dist (coord x.2 * a) (coord y.2 * a) by rw [Real.dist_eq, ← sub_mul, abs_mul, abs_of_pos ha]]
    exact le_sqrt_of_sq_le (le_add_of_nonneg_left (sq_nonneg _))
  refine le_trans ?_ (add_le_add_right hd _)
  rw [wall, wall, ← add_mul]
  apply mul_le_mul_of_nonneg_right _ ha.le
  unfold clearance
  rw [← min_add_add_right]
  apply le_min
  · linarith [min_le_left (coord x.2) (width W - coord x.2), le_abs_self (coord x.2-coord y.2)]
  · linarith [min_le_right (coord x.2) (width W - coord x.2), neg_le_abs (coord x.2-coord y.2)]

theorem exit_distance (ha : 0 < a) (hr : 0 ≤ r) (x y : Site T W)
    (hy : law a x r y ≠ 0) : r ≤ periodicDist a x y ∧ periodicDist a x y ≤ r+a := by
  obtain ⟨hn,he⟩ := on_support (network T W) (disc a x r) x y hy
  constructor
  · by_contra! h
    exact hn (mem_filter.mpr ⟨mem_univ _,lt_of_le_of_lt dist_nonneg h,h.le⟩)
  rcases he with rfl|⟨z,hz,he⟩
  · rw [periodicDist,dist_self]; positivity
  have hb : periodicDist a z y ≤ a := by
    by_contra! hh
    exact he (locality (periodicDist a) a (fun _ _ => dist_comm _ _) (time_bond ha)
      (space_bond ha) z y (by rintro rfl; exact hn hz) hh)
  exact (dist_triangle _ (position a z) _).trans (add_le_add (mem_filter.mp hz).2.2 hb)

theorem constant_harmonic (ha : 0 < a) (x : Site T W) (hx : a < wall a x) :
    (laplacian T W *ᵥ (fun _ => (1:ℝ))) x = 0 := by
  rcases x with ⟨t,i⟩
  have hc : 1 < clearance i := lt_of_mul_lt_mul_right (by rw [one_mul]; exact hx) ha.le
  have hl : leftValue (fun _ => (1:ℝ)) t i = 1 := by
    cases i using Fin.cases with
    | zero => exact False.elim (by simpa [coord] using (lt_min_iff.mp hc).1)
    | succ j => simp [leftValue]
  have hu : rightValue (fun _ => (1:ℝ)) t i = 1 := by
    cases i using Fin.lastCases with
    | last =>
      have he := (lt_min_iff.mp hc).2
      simp only [coord,width,Fin.val_last] at he
      linarith
    | cast j => simp [rightValue]
  rw [laplacian_at, hl, hu]
  norm_num

theorem law_mass (ha : 0 < a) (x : Site T W) (hx : r+a < wall a x) :
    ∑ y, law a x r y = 1 := by
  have hh := exit_unique (network T W) (disc a x r) (fun _ => (1:ℝ))
    (fun y hy => constant_harmonic ha y (by
      linarith [wall_lipschitz ha x y,(mem_filter.mp hy).2.2])) x
  simpa only [law,mul_one] using hh

end Toda.Cylinder.Mode
