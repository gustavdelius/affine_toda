import BallGreen

open Real Finset Toda.Newton
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode
variable {T W : ℕ} {a P L r : ℝ}

theorem self_cost (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x : Site T W) (hr : r ≤ 2*P+L) :
    spread (green T W) (law a x r) (law a x r) ≤
      log ((2*P+L)/max r a)/(2*π) + upperCost P L := by
  have hp : 0 < P := by rw [← ht]; positivity
  have hl : 0 < L := by rw [← hw]; positivity
  have hh : a ≤ P := by rw [← ht]; nlinarith [(Nat.cast_nonneg (α := ℝ) T)]
  have hd := ha.trans_le (le_max_right r a)
  apply (self_bounds (network T W) (disc a x r) x).2
  · exact add_nonneg (div_nonneg (log_nonneg ((one_le_div hd).mpr
      (max_le hr (by linarith)))) (by positivity)) (upperCost_nonneg hp hl)
  intro y hy
  have h : r ≤ periodicDist a x y := by
    by_contra! he
    exact hy (mem_filter.mpr ⟨mem_univ _,lt_of_le_of_lt dist_nonneg he,he.le⟩)
  refine (log_bound ha ht hw x y).trans (add_le_add ?_ (by unfold upperCost; linarith))
  apply div_le_div_of_nonneg_right _ (by positivity)
  have h1 : 0 < max (periodicDist a x y) a := hd.trans_le (max_le_max h le_rfl)
  exact log_le_log (by positivity) (div_le_div_of_nonneg_left (by positivity) hd (max_le_max h le_rfl))

variable {I J R : Type} [Fintype I] [DecidableEq I] [DecidableEq J] [Fintype R]
    {Q : ℝ} {m : ℕ}

def peers (f : I → J) (i : I) := (univ.erase i).filter (fun j => f j = f i)

def Apart (a : ℝ) (x : I → Site T W) (f : I → J) (r : J → ℝ) : Prop :=
  ∀ i j, f j ≠ f i → r (f i) + r (f j) + a < periodicDist a (x i) (x j) ∨
    (r (f i) = 0 ∧ r (f j) = 0)

theorem unit_error (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x : I → Site T W) (q : I → Field R) (f : I → J) (r : J → ℝ)
    (hr : ∀ i, 0 ≤ r (f i)) (hq : ∀ i, ‖q i‖ ≤ Q) (hs : Apart a x f r) (i : I)
    (hm : (peers f i).card ≤ m) :
    (∑ j ∈ peers f i, ⟪q i,q j⟫ * pairProfile a (r (f i)) (x i) (x j)) -
      (∑ j ∈ univ.erase i, ⟪q i,q j⟫ * correction a (x i) (x j) (r (f i)) (r (f j))) ≤
      m * (Q^2 * cost P L) := by
  have hc : 0 ≤ cost P L := (profile_nonneg _ _).trans
    (cost_ge (by rw [← ht]; positivity) (by rw [← hw]; positivity))
  have he : ∀ j ∈ univ.erase i, j ∉ peers f i →
      ⟪q i,q j⟫ * correction a (x i) (x j) (r (f i)) (r (f j)) = 0 := by
    intro j hj hn
    have h : f j ≠ f i := fun hh => hn (mem_filter.mpr ⟨hj,hh⟩)
    rw [separated ha _ _ (hr i) (hr j) (hs i j h),mul_zero]
  rw [← sum_subset (show peers f i ⊆ univ.erase i from filter_subset _ _) he, ← sum_sub_distrib]
  calc
    _ ≤ ∑ _j ∈ peers f i, Q^2 * cost P L := by
      apply sum_le_sum
      intro j hj
      rw [(mem_filter.mp hj).2, ← mul_sub]
      refine (le_abs_self _).trans ?_
      rw [abs_mul,abs_sub_comm]
      apply mul_le_mul _ (pair_error ha ht hw _ _ (hr i)) (abs_nonneg _) (sq_nonneg _)
      rw [sq]
      exact (abs_real_inner_le_norm _ _).trans (mul_le_mul (hq i) (hq j) (norm_nonneg _)
        ((norm_nonneg _).trans (hq i)))
    _ ≤ _ := by
      rw [sum_const,nsmul_eq_mul]
      exact mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hm) (by positivity)

end Toda.Cylinder.Mode
