import BallOverlap

open Real Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P L r : ℝ}

theorem ball_upper (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hr : 0 ≤ r) :
    localGreen (laplacian T W) (disc a x r) x y ≤
      profile r (max (periodicDist a x y) a) + cost P L := by
  have he := correction_upper ha ht hw x y le_rfl hr
  rw [correction,overlap_eq (network T W),show disc a y 0 = ∅ by simp [disc],sum_empty,add_zero] at he
  exact he.trans (add_le_add_left (profile_mono (le_min hr (wall_pos ha y).le)
    (min_le_left _ _) (ha.trans_le (le_max_right _ _)) le_rfl) _)

theorem ball_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hr : a ≤ r) (hx : r ≤ wall a x) (hy : periodicDist a x y ≤ r/2) :
    log (r/max (periodicDist a x y) a)/(2*π) ≤
      localGreen (laplacian T W) (disc a x r) x y + cost P L + profile 2 1 := by
  have h := ha.trans_le hr
  have hd : 0 < max (periodicDist a x y) a := ha.trans_le (le_max_right _ _)
  have hh : r/2 ≤ min r (wall a y) := le_min (by linarith) (by linarith [wall_lipschitz ha x y])
  have hm := (profile_mono (by positivity) hh hd le_rfl).trans (local_lower ha ht hw x y r)
  have he : profile r (r/2) ≤ profile 2 1 := profile_ratio (by field_simp; linarith)
  have hc := (profile_cut (b := r) (by positivity : 0 < r/2) hd).trans (add_le_add he hm)
  rw [add_comm (profile 2 1)] at hc
  unfold profile at hc
  rwa [max_eq_right ((one_le_div hd).mpr (max_le (by linarith) hr))] at hc

def pairProfile (a r : ℝ) (x y : Site T W) :=
  profile (min r (√(wall a x * wall a y))) (max (periodicDist a x y) a)

theorem pair_error (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hr : 0 ≤ r) :
    |correction a x y r r - pairProfile a r x y| ≤ cost P L := by
  have hh (u v : Site T W) (h : wall a u ≤ wall a v) :
      |correction a u v r r - pairProfile a r u v| ≤ cost P L := by
    have hu := wall_pos ha u
    have hv := wall_pos ha v
    have hd : 0 < max (periodicDist a u v) a := ha.trans_le (le_max_right _ _)
    have h1 : wall a u ≤ √(wall a u * wall a v) :=
      le_sqrt_of_sq_le (by nlinarith)
    have h2 : √(wall a u * wall a v) ≤ wall a v :=
      sqrt_le_iff.mpr ⟨hv.le, by nlinarith⟩
    have hl := (profile_mono (le_min hr (by positivity)) (min_le_min le_rfl h2) hd le_rfl).trans
      (correction_lower ha ht hw u v r r)
    have he := correction_upper ha ht hw v u hr le_rfl
    rw [correction_symm,show periodicDist a v u = periodicDist a u v from dist_comm _ _] at he
    have hg := he.trans (add_le_add_left (profile_mono (le_min hr hu.le)
      (min_le_min le_rfl h1) hd le_rfl) _)
    unfold pairProfile
    rw [abs_le]
    constructor <;> linarith
  rcases le_total (wall a x) (wall a y) with h|h
  · exact hh x y h
  rw [correction_symm, show pairProfile a r x y = pairProfile a r y x by
    rw [pairProfile,pairProfile,mul_comm (wall a x),periodicDist,periodicDist,dist_comm]]
  exact hh y x h

end Toda.Cylinder.Mode
