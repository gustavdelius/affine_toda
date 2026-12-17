import PairScale

open Real Finset Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {I R : Type} [DecidableEq I] [Fintype R] {s : Finset I}
    {p Q t : ℝ} {q : I → Field R}

def interaction (p : ℝ) (q : I → Field R) (i j : I) :=
  if i = j then 0 else -(p/(4*π)) * ⟪q i, q j⟫

theorem interaction_total (p : ℝ) (q : I → Field R) (s : Finset I) :
    rect s (interaction p q) = p/(4*π) * ((∑ i ∈ s, ‖q i‖^2) - ‖∑ i ∈ s, q i‖^2) := by
  have hh (i : I) (hi : i ∈ s) : ∑ j ∈ s, interaction p q i j =
      p/(4*π) * (‖q i‖^2 - ⟪q i, ∑ j ∈ s, q j⟫) := by
    rw [inner_sum,← sum_erase_add _ (interaction p q i) hi,
      ← sum_erase_add s (fun j => ⟪q i, q j⟫) hi, real_inner_self_eq_norm_sq]
    have he : ∑ j ∈ s.erase i, interaction p q i j =
        -(p/(4*π)) * ∑ j ∈ s.erase i, ⟪q i,q j⟫ := by
      rw [mul_sum]
      apply sum_congr rfl
      intro j hj
      exact ite_eq_right (mem_erase.mp hj).1.symm
    rw [he,interaction,ite_eq_left rfl]
    ring
  unfold rect
  rw [sum_congr rfl hh, ← mul_sum,sum_sub_distrib, ← sum_inner,real_inner_self_eq_norm_sq]

def Subcritical (s : Finset I) (q : I → Field R) (p t : ℝ) :=
  ∀ u ⊆ s, 2 ≤ u.card →
    p/(4*π) * ((∑ i ∈ u, ‖q i‖^2) - ‖∑ i ∈ u, q i‖^2) ≤ t*((u.card:ℝ)-1)

theorem interaction_budget (h : Subcritical s q p t) : Budget s (interaction p q) t := by
  intro u hu hn
  rw [interaction_total]
  by_cases he : 2 ≤ u.card
  · exact h u hu he
  have hp := card_pos.mpr hn
  obtain ⟨i,rfl⟩ := card_eq_one.mp (by omega : u.card = 1)
  simp

theorem interaction_abs (hp : 0 ≤ p) (hq : ∀ i ∈ s, ‖q i‖ ≤ Q) (i : I) (hi : i ∈ s)
    (j : I) (hj : j ∈ s) : |interaction p q i j| ≤ p/(4*π)*Q^2 := by
  unfold interaction
  split
  · rw [abs_zero]; positivity
  rw [abs_mul,abs_neg,abs_of_nonneg (by positivity : 0 ≤ p/(4*π)),sq]
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  exact (abs_real_inner_le_norm _ _).trans
    (mul_le_mul (hq i hi) (hq j hj) (norm_nonneg _) ((norm_nonneg _).trans (hq i hi)))

variable {T W m : ℕ} {a r : ℝ} {z : I → ℝ}

theorem charge_bound (x : I → Site T W) (hm : s.card ≤ m) (ha : 0 < a) (hr : 0 ≤ r)
    (hp : 0 ≤ p) (ht : 0 ≤ t) (hq : ∀ i ∈ s, ‖q i‖ ≤ Q) (h : Subcritical s q p t)
    (hz : ∀ i ∈ s, 0 ≤ z i) (he : ∀ i ∈ s, ∀ j ∈ s, i ≠ j →
        pairScale a r (x i) (x j) ≤ max (z i) (z j)) :
    ∑ i ∈ s, -(p/2) * (∑ j ∈ s.erase i, ⟪q i,q j⟫ * pairProfile a r (x i) (x j)) ≤
      t * ∑ i ∈ s, z i + loss m (p/(4*π)*Q^2) t (log 4) := by
  refine le_trans (le_of_eq ?_) (signed_pairs m hm ht (by positivity : 0 ≤ p/(4*π)*Q^2)
    (log_nonneg (by norm_num)) (log_nonneg (le_max_left _ _)) (scale_similarity s ha hr x)
    (interaction_budget h) (interaction_abs hp hq) hz he (fun _ _ => by simp [interaction]))
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j hj
  rw [interaction,ite_eq_right (mem_erase.mp hj).1.symm,scale_profile]
  ring

end Toda.Cluster
