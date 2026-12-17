import Cells

open Finset Toda.Cylinder
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L : ℝ} {N M T W : ℕ} {a D K γ r : ℝ} {R : Type} [Fintype R]
variable (x : Fin N → Point P) (v : Fin M → Point P)

def labelDist (r : ℝ) : Fin N ⊕ Fin M → ℝ≥0∞ :=
  Sum.elim (movingDist r x v) (fixedDist r x v)

theorem sep_le (i : Fin N ⊕ Fin M) : labelDist x v r i ≤ ENNReal.ofReal r := by
  cases i <;> exact inf_le_left.trans inf_le_left

theorem sep_pair (i j : Fin N ⊕ Fin M) (h : i ≠ j) :
    labelDist x v r i ≤ ENNReal.ofReal (distance (Sum.elim x v i) (Sum.elim x v j)) := by
  cases i with
  | inl i =>
    cases j with
    | inl j =>
      exact inf_le_right.trans (Finset.inf_le (mem_erase.mpr
        ⟨fun e => h (congrArg Sum.inl e.symm),mem_univ j⟩))
    | inr j => exact inf_le_left.trans (inf_le_right.trans (Finset.inf_le (mem_univ j)))
  | inr i =>
    cases j with
    | inl j =>
      have hd : distance (v i) (x j) = distance (x j) (v i) := by
        unfold distance
        rw [dist_comm, dist_comm (v i).2]
      simp only [Sum.elim_inl, Sum.elim_inr, hd]
      exact inf_le_right.trans (Finset.inf_le (mem_univ j))
    | inr j =>
      exact inf_le_left.trans (inf_le_right.trans (Finset.inf_le (mem_erase.mpr
        ⟨fun e => h (congrArg Sum.inr e.symm),mem_univ j⟩)))

theorem distance_pos {u w : Point P} (h : u ≠ w) : 0 < distance u w := by
  have : 0 < dist u.1 w.1 ∨ 0 < dist u.2 w.2 := by
    rw [← lt_max_iff, ← Prod.dist_eq]
    exact dist_pos.mpr h
  unfold distance
  rcases this with h | h <;> positivity

theorem sep_positive (hr : 0 < r) (hx : Function.Injective (Sum.elim x v))
    (i : Fin N ⊕ Fin M) : 0 < (labelDist x v r i).toReal := by
  apply ENNReal.toReal_pos _ (ne_top_of_le_ne_top ENNReal.ofReal_ne_top (sep_le x v i))
  apply ne_of_gt
  have hp (i j : Fin N ⊕ Fin M) (h : i ≠ j) :
      0 < ENNReal.ofReal (distance (Sum.elim x v i) (Sum.elim x v j)) :=
    ENNReal.ofReal_pos.mpr (distance_pos (hx.ne h))
  cases i with
  | inl i =>
    simp only [labelDist, Sum.elim_inl, movingDist, lt_inf_iff,
      Finset.lt_inf_iff (by simp : (0 : ℝ≥0∞) < ⊤), mem_univ, forall_true_left]
    exact ⟨⟨ENNReal.ofReal_pos.mpr hr, fun j => hp (.inl i) (.inr j) (by simp)⟩,
      fun j hj => hp (.inl i) (.inl j) (by simpa using (mem_erase.mp hj).1.symm)⟩
  | inr i =>
    simp only [labelDist, Sum.elim_inr, fixedDist, lt_inf_iff,
      Finset.lt_inf_iff (by simp : (0 : ℝ≥0∞) < ⊤), mem_univ, forall_true_left]
    exact ⟨⟨ENNReal.ofReal_pos.mpr hr,
      fun j hj => hp (.inr i) (.inr j) (by simpa using (mem_erase.mp hj).1.symm)⟩,
      fun j => hp (.inl j) (.inr i) (by simp)⟩

theorem cell_integrand (ha : 0 < a) (hK : 0 ≤ K) (hG : LogBound T W a D K)
    (s : Fin N ⊕ Fin M → Site T W) (q : Fin N ⊕ Fin M → Field R)
    (hq : ∀ i, ‖q i‖ ^ 2 / (4 * Real.pi) ≤ γ)
    (hD : cutoff T W a ≤ D) (hr : 0 < r) (hc : r ≤ cutoff T W a)
    (hx : Function.Injective (Sum.elim x v))
    (h : ∀ i j, distance (Sum.elim x v i) (Sum.elim x v j) ≤
      periodicDist a (s i) (s j) + 2 * a) :
    wickInteraction (green T W) s q ≤
      prefactor D K γ ^ (N + M) * (integrand r γ v x).toReal := by
  have hc' (i) : (labelDist x v r i).toReal ≤ cutoff T W a := by
    refine (ENNReal.toReal_mono ENNReal.ofReal_ne_top (sep_le x v i)).trans ?_
    rwa [ENNReal.toReal_ofReal hr.le]
  have hp (i j) (hij : i ≠ j) :
      (labelDist x v r i).toReal ≤ periodicDist a (s i) (s j) + 2 * a := by
    refine (ENNReal.toReal_mono ENNReal.ofReal_ne_top (sep_pair x v i j hij)).trans ?_
    rw [ENNReal.toReal_ofReal (show 0 ≤ distance (Sum.elim x v i) (Sum.elim x v j) from Real.sqrt_nonneg _)]
    exact h i j
  refine (cell_majorant ha hK hG s q _ hq hD (sep_positive x v hr hx) hc' hp).trans_eq ?_
  simp only [Fintype.card_sum, Fintype.card_fin, Fintype.prod_sum_type, labelDist, integrand,
    Sum.elim_inl, Sum.elim_inr, ENNReal.toReal_mul, ENNReal.toReal_prod, ENNReal.toReal_rpow]

end Toda.NN
