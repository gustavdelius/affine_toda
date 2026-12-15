import Window

open Matrix Finset
open scoped RealInnerProductSpace
noncomputable section
set_option autoImplicit false
namespace Toda.Newton

variable {S : Type} [Fintype S] [DecidableEq S] {L : Matrix S S ℝ}

/-- Dirichlet Green function, extended by zero in the source. -/
def localGreen (L : Matrix S S ℝ) (B : Finset S) (x y : S) :=
  if y ∈ B then (system L B)⁻¹ x y else 0

theorem local_equation (h : Network L) (B : Finset S) (y i : S) :
    (system L B *ᵥ (fun x => localGreen L B x y)) i =
      if i ∈ B ∧ i = y then 1 else 0 := by
  have hh := congrArg (fun A : Matrix S S ℝ => A i y) (solve h B)
  change (system L B * (system L B)⁻¹) i y = (1 : Matrix S S ℝ) i y at hh
  simp only [Matrix.mul_apply, Matrix.one_apply] at hh
  by_cases hy : y ∈ B <;> simp [localGreen, hy, mulVec, dotProduct, hh] <;> grind

theorem local_zero (h : Network L) (B : Finset S) (x y : S) (hx : x ∉ B) :
    localGreen L B x y = 0 := by
  have hh := local_equation h B y x
  rwa [system_apply, ite_eq_right hx, ite_eq_right (by simp [hx])] at hh

theorem local_nonneg (h : Network L) (B : Finset S) (x y : S) : 0 ≤ localGreen L B x y := by
  suffices (0 : S → ℝ) ≤ (fun i => localGreen L B i y) from this x
  apply system_mono h B
  intro i
  rw [mulVec_zero, Pi.zero_apply, local_equation h]
  split <;> norm_num

theorem green_split (h : Network L) (B : Finset S) (x y : S) :
    L⁻¹ x y = localGreen L B x y + ∑ z, mu L B x z * L⁻¹ z y := by
  let f := fun i => L⁻¹ i y - localGreen L B i y
  have hf (i) (hi : i ∈ B) : (L *ᵥ f) i = 0 := by
    have he := local_equation h B y i
    rw [system_apply, ite_eq_left hi] at he
    change (L *ᵥ ((fun j => L⁻¹ j y) - fun j => localGreen L B j y)) i = 0
    rw [mulVec_sub, Pi.sub_apply, green_column h, he]
    simp [hi]
  have he := exit_unique h B f hf x
  rw [add_comm, ← sub_eq_iff_eq_add]
  refine he.symm.trans (sum_congr rfl ?_)
  intro z _
  by_cases hz : z ∈ B
  · simp [mu,hz]
  · simp [f,local_zero h B z y hz]

def overlap (L : Matrix S S ℝ) (B D : Finset S) (x y : S) :=
  L⁻¹ x y - spread L⁻¹ (mu L B x) (mu L D y)

theorem overlap_eq (h : Network L) (B D : Finset S) (x y : S) :
    overlap L B D x y = localGreen L B x y +
      ∑ z ∈ D, mu L B x z * localGreen L D y z := by
  have he : spread L⁻¹ (mu L B x) (mu L D y) =
      ∑ z, mu L B x z * ∑ w, mu L D y w * L⁻¹ w z := by
    unfold spread
    simp_rw [Finset.sum_mul, Finset.mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro z _
    apply sum_congr rfl
    intro w _
    rw [green_symm h z w]
    ring
  rw [overlap, he, green_split h B x y, add_sub_assoc, ← sum_sub_distrib]
  congr 1
  rw [← sum_subset (subset_univ D) (f := fun z => mu L B x z * L⁻¹ z y -
      mu L B x z * ∑ w, mu L D y w * L⁻¹ w z) (by
    intro z _ hz
    rw [mean_green h D y z hz, green_symm h y z, sub_self])]
  apply sum_congr rfl
  intro z _
  rw [green_symm h z y, green_split h D y z]
  ring

theorem overlap_nonneg (h : Network L) (B D : Finset S) (x y : S) :
    0 ≤ overlap L B D x y := by
  rw [overlap_eq h]
  exact add_nonneg (local_nonneg h _ _ _) (sum_nonneg fun _ _ =>
    mul_nonneg (exit_nonneg h _ _ _) (local_nonneg h _ _ _))

variable {I R : Type} [Fintype I] [DecidableEq I] [Fintype R]

/-- Signed overlap correction written as half the sum over ordered pairs. -/
theorem overlap_identity (L : Matrix S S ℝ) (B : I → Finset S) (x : I → S)
    (q : I → Field R) :
    let p := fun i => mu L (B i) (x i);
    -(∑ i, ∑ j ∈ univ.erase i, ⟪q i,q j⟫ * L⁻¹ (x i) (x j)) / 2 =
      -(∑ i, ∑ j, ⟪q i,q j⟫ * spread L⁻¹ (p i) (p j)) / 2 +
      (∑ i, ‖q i‖ ^ 2 * spread L⁻¹ (p i) (p i)) / 2 -
      (∑ i, ∑ j ∈ univ.erase i, ⟪q i,q j⟫ * overlap L (B i) (B j) (x i) (x j)) / 2 := by
  intro p
  have he (i : I) :
      ∑ j, ⟪q i,q j⟫ * spread L⁻¹ (p i) (p j) =
      (∑ j ∈ univ.erase i, ⟪q i,q j⟫ * L⁻¹ (x i) (x j)) -
      (∑ j ∈ univ.erase i, ⟪q i,q j⟫ * overlap L (B i) (B j) (x i) (x j)) +
      ‖q i‖ ^ 2 * spread L⁻¹ (p i) (p i) := by
    rw [← sum_erase_add _ _ (mem_univ i), real_inner_self_eq_norm_sq, ← sum_sub_distrib]
    congr 1
    apply sum_congr rfl
    intro j _
    unfold overlap p
    ring
  simp_rw [he, sum_add_distrib, sum_sub_distrib]
  ring

end Toda.Newton
