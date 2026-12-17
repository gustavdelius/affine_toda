import WallTriangle
open Real Finset Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {T W : ℕ} {a : ℝ}

def pairScale (a r : ℝ) (x y : Site T W) :=
  log (ratio r (wall a x) (wall a y) (max (periodicDist a x y) a))

theorem scale_profile (a r : ℝ) (x y : Site T W) :
    pairProfile a r x y = pairScale a r x y / (2*π) := rfl

theorem pairScale_nonneg (a r : ℝ) (x y : Site T W) : 0 ≤ pairScale a r x y :=
  log_nonneg (le_max_left _ _)

theorem pairScale_le (ha : 0 < a) (r : ℝ) (x y : Site T W) :
    pairScale a r x y ≤ log (max 1 (r/max (periodicDist a x y) a)) := by
  unfold pairScale ratio
  exact log_le_log (by positivity) (max_le_max le_rfl
    (div_le_div_of_nonneg_right (min_le_left _ _) (ha.trans_le (le_max_right _ _)).le))

theorem pairScale_symm (a r : ℝ) (x y : Site T W) : pairScale a r x y = pairScale a r y x := by
  rw [pairScale,pairScale,ratio,ratio,mul_comm (wall a x),periodicDist,periodicDist,dist_comm]

theorem pairScale_triangle (ha : 0 < a) (r : ℝ) (x y z : Site T W) :
    min (pairScale a r x y) (pairScale a r y z) ≤ pairScale a r x z + log 4 := by
  have hd (u v : Site T W) : 0 < max (periodicDist a u v) a := ha.trans_le (le_max_right _ _)
  have h1 : wall a y ≤ wall a x + max (periodicDist a x y) a := by
    rw [show periodicDist a x y = periodicDist a y x from dist_comm _ _]
    exact (wall_lipschitz ha y x).trans (add_le_add_right (le_max_left _ _) _)
  have h2 : wall a y ≤ wall a z + max (periodicDist a y z) a :=
    (wall_lipschitz ha y z).trans (add_le_add_right (le_max_left _ _) _)
  have h3 : max (periodicDist a x z) a ≤
      max (periodicDist a x y) a + max (periodicDist a y z) a := by
    apply max_le
    · exact (dist_triangle _ (position a y) _).trans (add_le_add (le_max_left _ _) (le_max_left _ _))
    exact (le_max_right _ _).trans (le_add_of_nonneg_right (hd y z).le)
  have hp (u v : Site T W) : 0 < ratio r (wall a u) (wall a v) (max (periodicDist a u v) a) :=
    one_pos.trans_le (le_max_left _ _)
  have he := log_le_log (lt_min (hp x y) (hp y z)) (ratio_triangle
    (wall_pos ha x) (wall_pos ha y) (wall_pos ha z) (hd x y) (hd y z) (hd x z) h1 h2 h3)
  rw [log_mul (by norm_num) (hp x z).ne',add_comm] at he
  unfold pairScale
  rcases le_total (ratio r (wall a x) (wall a y) (max (periodicDist a x y) a))
      (ratio r (wall a y) (wall a z) (max (periodicDist a y z) a)) with h|h
  · rw [min_eq_left h] at he
    exact (min_le_left _ _).trans he
  rw [min_eq_right h] at he
  exact (min_le_right _ _).trans he

theorem scale_similarity {I : Type} (s : Finset I) (ha : 0 < a) {r : ℝ} (hr : 0 ≤ r)
    (x : I → Site T W) :
    Similarity s (fun i j => pairScale a r (x i) (x j)) (log 4) (log (max 1 (r/a))) where
  sym _ _ := pairScale_symm _ _ _ _
  pos _ _ _ _ _ := pairScale_nonneg _ _ _ _
  cap i _ j _ _ := (pairScale_le ha r _ _).trans (log_le_log (by positivity)
    (max_le_max le_rfl (div_le_div_of_nonneg_left hr ha (le_max_right _ _))))
  tri _ _ _ _ _ _ _ _ _ := pairScale_triangle ha _ _ _ _

end Toda.Cluster
