import BlockEnergy

open Real Finset Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {I J R : Type} [Fintype I] [DecidableEq I] [DecidableEq J] [Fintype R]
    {T W m : ℕ} {a P L p Q t : ℝ} {z : I → ℝ}

def stabilityCost (P L p Q t : ℝ) (m : ℕ) :=
  p * unitCost P L Q m + loss m (p/(4*π)*Q^2) t (log 4)

def dimension (p : ℝ) (q : Field R) := p * ‖q‖^2/(4*π)

theorem signed_majorant (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x : I → Site T W) (q : I → Field R) (f : I → J) (r : J → ℝ)
    (hr : ∀ i, 0 ≤ r (f i)) (hd : ∀ i, r (f i) ≤ 2*P+L)
    (hq : ∀ i, ‖q i‖ ≤ Q) (hs : Apart a x f r) (hm : ∀ i, (block f i).card ≤ m)
    (hp : 0 ≤ p) (ht' : 0 ≤ t) (h : ∀ i, Subcritical (block f i) q p t)
    (hz : ∀ i, 0 ≤ z i) (he : ∀ i j, f i = f j → i ≠ j →
        pairScale a (r (f i)) (x i) (x j) ≤ max (z i) (z j)) :
    p * log (wickInteraction (green T W) x q) ≤
      Fintype.card I * stabilityCost P L p Q t m +
      (∑ i, dimension p (q i) * log ((2*P+L)/max (r (f i)) a)) + t * ∑ i, z i := by
  have hn (i) : (peers f i).card ≤ m := by
    rw [peers_eq]
    exact (card_le_card (erase_subset _ _)).trans (hm i)
  have hm' := unit_majorant ha ht hw x q f r hr hd hq hs hn
  rw [← exp_sum, ← exp_add] at hm'
  have hh := log_le_log (by unfold wickInteraction; positivity) hm'
  rw [log_exp] at hh
  refine (mul_le_mul_of_nonneg_left hh hp).trans ?_
  let U := fun i => ∑ j ∈ peers f i, ⟪q i,q j⟫ * pairProfile a (r (f i)) (x i) (x j)
  have hi (i) : p * unitTerm a (2*P+L) x q f r i =
      dimension p (q i) * log ((2*P+L)/max (r (f i)) a) + -(p/2) * U i := by
    unfold unitTerm dimension U
    ring
  rw [mul_add, mul_sum, sum_congr rfl (fun i _ => hi i), sum_add_distrib, stabilityCost]
  have hb := block_energy x q f r hm ha hr hp ht' hq h hz he
  unfold U
  linarith

end Toda.Cluster
