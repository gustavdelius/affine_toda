import SpreadLower

open Real Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P L r s : ℝ}

def correction (a : ℝ) (x y : Site T W) (r s : ℝ) :=
  overlap (laplacian T W) (disc a x r) (disc a y s) x y

theorem separated (ha : 0 < a) (x y : Site T W) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (h : r+s+a < periodicDist a x y ∨ (r = 0 ∧ s = 0)) :
    correction a x y r s = 0 := by
  rw [correction, overlap_eq (network T W)]
  rcases h with h|⟨rfl,rfl⟩
  · have hn : y ∉ disc a x r := fun hy => by linarith [(mem_filter.mp hy).2.2]
    rw [localGreen, ite_eq_right hn, zero_add]
    apply sum_eq_zero
    intro z hz
    apply mul_eq_zero_of_left
    by_contra he
    have ht : periodicDist a x y ≤ periodicDist a x z + periodicDist a y z := by
      unfold periodicDist
      rw [dist_comm (position a y) (position a z)]
      exact dist_triangle _ _ _
    linarith [(exit_distance ha hr x z he).2, (mem_filter.mp hz).2.2]
  simp [disc,localGreen]

theorem correction_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (r s : ℝ) :
    profile (min r (wall a y)) (max (periodicDist a x y) a) ≤
      correction a x y r s + cost P L := by
  rw [correction, overlap_eq (network T W)]
  refine (local_lower ha ht hw x y r).trans (add_le_add_left (le_add_of_nonneg_right ?_) _)
  exact sum_nonneg fun _ _ => mul_nonneg (exit_nonneg (network T W) _ _ _)
    (local_nonneg (network T W) _ _ _)

theorem correction_upper (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hs : 0 ≤ s) (hr : s ≤ r) :
    correction a x y r s ≤
      profile (min r (wall a y)) (max (periodicDist a x y) a) + cost P L := by
  by_cases h : periodicDist a x y ≤ r+s+a
  · let d := max (periodicDist a x y) a
    have hd : 0 < d := ha.trans_le (le_max_right _ _)
    have hb := wall_pos ha y
    have he : profile (wall a y) d ≤ profile (min r (wall a y)) d + profile (wall a y) (max r a) := by
      rcases le_total d r with h1|h1
      · rw [max_eq_left ((le_max_right _ _).trans h1),
          profile_split hb (hd.trans_le h1) hd h1]
      exact le_add_of_nonneg_of_le (profile_nonneg _ _)
        (profile_mono hb.le le_rfl (ha.trans_le (le_max_right _ _)) (max_le h1 (le_max_right _ _)))
    have hu : green T W x y ≤ profile (wall a y) d + upperCost P L :=
      (wall_bound ha ht hw x y).trans (add_le_add_left
        (profile_mono (le_min (wall_pos ha x).le hb.le) (min_le_right _ _) hd le_rfl) _)
    have hl := spread_lower ha ht hw x y hs hr h
    change green T W x y - spread (green T W) (law a x r) (law a y s) ≤
      profile (min r (wall a y)) d + cost P L
    unfold cost
    linarith
  rw [separated ha x y (hs.trans hr) hs (Or.inl (lt_of_not_ge h))]
  exact add_nonneg (profile_nonneg _ _) ((profile_nonneg _ _).trans
    (cost_ge (by rw [← ht]; positivity) (by rw [← hw]; positivity)))

theorem correction_symm (a : ℝ) (x y : Site T W) (r s : ℝ) :
    correction a x y r s = correction a y x s r := by
  unfold correction overlap spread
  rw [green_symm (network T W) x y]
  simp_rw [sum_mul]
  apply congrArg (fun z : ℝ => (laplacian T W)⁻¹ y x - z)
  rw [sum_comm]
  apply sum_congr rfl
  intro z _
  apply sum_congr rfl
  intro w _
  rw [green_symm (network T W) z w]
  ring

end Toda.Cylinder.Mode
