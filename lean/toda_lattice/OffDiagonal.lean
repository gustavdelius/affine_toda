import LowerBand

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P b : ℝ}

def lowerCost := 10 + π/2 + (1+log 4)/(2*π)

theorem lowerCost_nonneg : 0 ≤ lowerCost := by
  have hh := log_nonneg (show (1:ℝ) ≤ 4 by norm_num)
  unfold lowerCost
  positivity

/-- Lower logarithmic bound with a free physical scale b. -/
theorem wall_lower (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (x y : Site T W)
    (hx : b ≤ wall a x) (hp : b ≤ P) :
    log (max 1 (b/max (periodicDist a x y) a))/(2*π) - lowerCost ≤ green T W x y := by
  let d := max (periodicDist a x y) a
  have hd : 0 < d := ha.trans_le (le_max_right _ _)
  by_cases hh : b ≤ d
  · rw [max_eq_left ((div_le_one hd).mpr hh), log_one, zero_div]
    exact (sub_nonpos.mpr lowerCost_nonneg).trans (Toda.Newton.green_nonneg (network T W) x y)
  have hb := hd.trans (lt_of_not_ge hh)
  rw [max_eq_right ((one_le_div hd).mpr (le_of_not_ge hh)), folded]
  have h1 := part_lower ha ht x y hb hx hp (T/2) (by omega) le_rfl
  have h2 := part_lower ha ht x y hb hx hp ((T+1)/2) le_rfl (by omega)
  have h0 : 0 ≤ kernel 0 x.2 y.2 / ((T:ℝ)+1) :=
    div_nonneg (kernel_nonneg le_rfl _ _) (by positivity)
  change log (b/d)/(2*π) - lowerCost ≤ _
  rw [show log (b/d)/(2*π) - lowerCost =
      2*((log (b/d) - log 4 - 1)/(4*π)) - 2*(5+π/4) by unfold lowerCost; ring]
  unfold d
  linarith

end Toda.Cylinder.Mode
