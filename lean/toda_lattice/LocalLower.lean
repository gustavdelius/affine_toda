import Profile

open Real Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ} {a P L r : ℝ}

def cost (P L : ℝ) := lowerCost + profile L P + upperCost P L + profile 16 1

theorem cost_ge (hp : 0 < P) (hl : 0 < L) : profile 16 1 ≤ cost P L :=
  le_add_of_nonneg_left (add_nonneg (add_nonneg lowerCost_nonneg (profile_nonneg _ _))
    (upperCost_nonneg hp hl))

theorem exit_upper (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hr : 0 < r) (h : 2 * periodicDist a x y ≤ r) :
    (∑ z, law a x r z * green T W z y) ≤
      profile (wall a y) r + profile 16 1 + upperCost P L := by
  let K := profile (wall a y) r + profile 16 1 + upperCost P L
  have hk : 0 ≤ K := add_nonneg (add_nonneg (profile_nonneg _ _) (profile_nonneg _ _))
    (upperCost_nonneg (by rw [← ht]; positivity) (by rw [← hw]; positivity))
  calc
    _ ≤ ∑ z, law a x r z * K := by
      apply sum_le_sum
      intro z _
      by_cases hz : law a x r z = 0
      · simp [hz]
      have hh := (exit_distance ha hr.le x z hz).1
      have he : periodicDist a x z ≤ periodicDist a x y + periodicDist a z y := by
        unfold periodicDist
        rw [dist_comm (position a z) (position a y)]
        exact dist_triangle _ _ _
      have hd : r/2 ≤ max (periodicDist a z y) a :=
        le_trans (by linarith) (le_max_left _ _)
      refine mul_le_mul_of_nonneg_left ((wall_bound ha ht hw z y).trans
        (add_le_add_left ?_ _)) (exit_nonneg (network T W) _ _ _)
      refine (profile_mono (le_min (wall_pos ha z).le (wall_pos ha y).le) (min_le_right _ _)
        (by positivity) hd).trans ?_
      refine (profile_cut hr (by positivity : 0 < r/2)).trans (add_le_add_right (profile_ratio ?_) _)
      field_simp
      norm_num
    _ ≤ K := by
      rw [← sum_mul]
      exact mul_le_of_le_one_left hk (exit_mass (network T W) _ _)

theorem local_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (r : ℝ) :
    profile (min r (wall a y)) (max (periodicDist a x y) a) ≤
      localGreen (laplacian T W) (disc a x r) x y + cost P L := by
  let d := max (periodicDist a x y) a
  have hd : 0 < d := ha.trans_le (le_max_right _ _)
  by_cases hh : 2*d ≤ r
  · have hr : 0 < r := by linarith
    have hl := exit_upper ha ht hw x y hr
      ((mul_le_mul_of_nonneg_left (le_max_left _ _) (by norm_num : (0:ℝ) ≤ 2)).trans hh)
    have hg := global_lower ha ht hw y x
    rw [show periodicDist a y x = periodicDist a x y from dist_comm _ _,
      green, green_symm (network T W), green_split (network T W) (disc a x r)] at hg
    have he := profile_split (wall_pos ha y) hr hd (by linarith)
    unfold d at he
    unfold law green at hl
    unfold cost
    linarith
  refine le_trans (profile_ratio (show min r (wall a y)/d ≤ 16/1 from ?_)) ?_
  · rw [div_one,div_le_iff₀ hd]
    linarith [min_le_left r (wall a y)]
  exact (cost_ge (by rw [← ht]; positivity) (by rw [← hw]; positivity)).trans
    (le_add_of_nonneg_left (local_nonneg (network T W) _ _ _))

end Toda.Cylinder.Mode
