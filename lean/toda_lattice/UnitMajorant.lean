import UnitError

open Real Finset Toda.Newton
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P L Q : ℝ} {m : ℕ}
    {I J R : Type} [Fintype I] [DecidableEq I] [DecidableEq J] [Fintype R]

def unitTerm (a D : ℝ) (x : I → Site T W) (q : I → Field R) (f : I → J) (r : J → ℝ) (i : I) :=
  ‖q i‖^2 * (log (D/max (r (f i)) a)/(2*π))/2 -
    (∑ j ∈ peers f i, ⟪q i,q j⟫ * pairProfile a (r (f i)) (x i) (x j))/2

def unitCost (P L Q : ℝ) (m : ℕ) := Q^2 * (upperCost P L + m * cost P L)/2

/-- The signed unit majorant. The fibre of f is the unit. We count each pair
twice and put one half of its exponent in each of the two factors. -/
theorem unit_majorant (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x : I → Site T W) (q : I → Field R) (f : I → J) (r : J → ℝ)
    (hr : ∀ i, 0 ≤ r (f i)) (hd : ∀ i, r (f i) ≤ 2*P+L)
    (hq : ∀ i, ‖q i‖ ≤ Q) (hs : Apart a x f r) (hm : ∀ i, (peers f i).card ≤ m) :
    wickInteraction (green T W) x q ≤
      exp (Fintype.card I * unitCost P L Q m) * ∏ i, exp (unitTerm a (2*P+L) x q f r i) := by
  let p := fun i => law a (x i) (r (f i))
  let E := fun i => spread (green T W) (p i) (p i)
  let F := fun i => ∑ j ∈ univ.erase i, ⟪q i,q j⟫ *
    correction a (x i) (x j) (r (f i)) (r (f j))
  have hc := upperCost_nonneg (show 0 < P by rw [← ht]; positivity)
    (show 0 < L by rw [← hw]; positivity)
  have hrow (i : I) : ‖q i‖^2 * E i / 2 - F i / 2 ≤
      unitCost P L Q m + unitTerm a (2*P+L) x q f r i := by
    have he : E i ≤ log ((2*P+L)/max (r (f i)) a)/(2*π) + upperCost P L :=
      self_cost ha ht hw _ (hd i)
    have hq' := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) (hq i) 2) hc
    have hh := unit_error ha ht hw x q f r hr hq hs i (hm i)
    unfold unitCost unitTerm F
    linarith [mul_le_mul_of_nonneg_left he (sq_nonneg ‖q i‖)]
  have ht' := sum_le_sum (s := univ) (fun i _ => hrow i)
  rw [sum_sub_distrib, ← sum_div, ← sum_div, sum_add_distrib, sum_const,
    card_univ,nsmul_eq_mul] at ht'
  rw [wickInteraction, ← exp_sum, ← exp_add, exp_le_exp]
  simp only [mul_comm (green T W _ _) _]
  rw [green,overlap_identity _ (fun i => disc a (x i) (r (f i)))]
  have hn := spread_pos (network T W).pd.inv.posSemidef p q
  change -(∑ i, ∑ j, ⟪q i,q j⟫ * spread (laplacian T W)⁻¹ (p i) (p j))/2 +
    (∑ i, ‖q i‖^2 * E i)/2 - (∑ i, F i)/2 ≤ _
  linarith

end Toda.Cylinder.Mode
