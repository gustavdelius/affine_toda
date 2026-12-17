import Exit
open Matrix Finset
open scoped RealInnerProductSpace
noncomputable section
set_option autoImplicit false
namespace Toda.Newton

variable {S : Type} [Fintype S] [DecidableEq S] {L : Matrix S S ℝ}

def spread (C : Matrix S S ℝ) (p q : S → ℝ) :=
  ∑ y, (∑ x, p x * C x y) * q y

theorem on_support (h : Network L) (B : Finset S) (s y : S) (hn : mu L B s y ≠ 0) :
    y ∉ B ∧ (s = y ∨ ∃ x ∈ B, L x y ≠ 0) := by
  refine ⟨fun hy => hn (by simp [mu, hy]), ?_⟩
  by_contra! hc
  have he := exit_unique h B (Pi.single y 1) (fun i hi => by
    rw [mulVec_single_one]; exact hc.2 i hi) s
  apply hn
  simpa [Pi.single_apply, hc.1] using he

theorem collapse (h : Network L) (B : Finset S) (s : S) (p : S → ℝ)
    (hp : ∀ y, p y ≠ 0 → y ∉ B) :
    spread L⁻¹ (mu L B s) p = ∑ y, p y * L⁻¹ y s := by
  apply sum_congr rfl
  intro y _
  by_cases hy : p y = 0
  · simp [hy]
  rw [mean_green h B s y (hp y hy), green_symm h s y, mul_comm]

theorem self_bounds (h : Network L) (B : Finset S) (s : S) :
    let E := spread L⁻¹ (mu L B s) (mu L B s)
    E ≤ L⁻¹ s s ∧ ∀ K : ℝ, 0 ≤ K → (∀ y ∉ B, L⁻¹ s y ≤ K) → E ≤ K := by
  dsimp only
  rw [collapse h B s _ (fun y hy => (on_support h B s y hy).1)]
  constructor
  · apply exit_dominated h B (fun y => L⁻¹ y s)
    intro i _
    rw [green_column h]; split <;> norm_num
  · intro K hk hu
    calc
      _ ≤ ∑ y, mu L B s y * K := by
        apply sum_le_sum
        intro y _
        by_cases hy : mu L B s y = 0
        · simp [hy]
        rw [green_symm h y s]
        exact mul_le_mul_of_nonneg_left (hu y (on_support h B s y hy).1) (exit_nonneg h B s y)
      _ ≤ K := by rw [← Finset.sum_mul]; exact mul_le_of_le_one_left hk (exit_mass h B s)

variable {I R : Type} [Fintype I] [DecidableEq I] [Fintype R]

omit [DecidableEq I] [DecidableEq S] in
theorem spread_pos {C : Matrix S S ℝ} (hc : C.PosSemidef) (p : I → S → ℝ) (q : I → EuclideanSpace ℝ R) :
    0 ≤ ∑ i, ∑ j, ⟪q i, q j⟫ * spread C (p i) (p j) := by
  let P : Matrix I S ℝ := Matrix.of p
  have hp := hc.mul_mul_conjTranspose_same P
  have entry (i j : I) : (P * C * Pᴴ) i j = spread C (p i) (p j) := by
    simp [Matrix.mul_apply, spread, P]
  have he (i j : I) : ⟪q i, q j⟫ = ∑ r, q i r * q j r := by
    rw [real_inner_comm, EuclideanSpace.inner_eq_star_dotProduct]
    simp [dotProduct]
  simp_rw [he, Finset.sum_mul]
  simp_rw [show ∀ i : I, (∑ j, ∑ r, q i r * q j r * spread C (p i) (p j)) =
      ∑ r, ∑ j, q i r * q j r * spread C (p i) (p j) from fun _ => Finset.sum_comm]
  rw [Finset.sum_comm]
  apply sum_nonneg
  intro r _
  simpa only [dotProduct, mulVec, Finset.mul_sum, entry, Pi.star_apply, star_trivial,
    mul_left_comm, mul_assoc, mul_comm] using hp.dotProduct_mulVec_nonneg (fun i => q i r)

theorem newton (h : Network L) (s : I → S) (B : I → Finset S) (q : I → EuclideanSpace ℝ R)
    (sep : ∀ i j, i ≠ j → s i ∉ B j)
    (gap : ∀ i j, i ≠ j → ∀ x ∈ B i, ∀ y ∈ B j, L x y = 0) :
    let p := fun i => mu L (B i) (s i);
    -(∑ i, ‖q i‖ ^ 2 * spread L⁻¹ (p i) (p i)) ≤
      ∑ i, ∑ j ∈ univ.erase i, ⟪q i, q j⟫ * L⁻¹ (s i) (s j) := by
  intro p
  have hoff (i j : I) (hne : i ≠ j) : spread L⁻¹ (p i) (p j) = L⁻¹ (s i) (s j) := by
    have ho : ∀ y, p j y ≠ 0 → y ∉ B i := by
      intro y hy
      rcases (on_support h (B j) (s j) y hy).2 with he | ⟨x,hx,hxy⟩
      · rw [← he]; exact sep j i hne.symm
      · exact fun hm => hxy (gap j i hne.symm x hx y hm)
    rw [collapse h (B i) (s i) _ ho, mean_green h _ _ _ (sep i j hne), green_symm h]
  rw [neg_le_iff_add_nonneg, ← sum_add_distrib]
  refine (spread_pos h.pd.inv.posSemidef p q).trans (le_of_eq ?_)
  apply sum_congr rfl
  intro i _
  rw [← sum_erase_add _ _ (mem_univ i), real_inner_self_eq_norm_sq]
  congr 1
  apply sum_congr rfl
  intro j hj
  rw [hoff i j (mem_erase.mp hj).1.symm]

end Toda.Newton
