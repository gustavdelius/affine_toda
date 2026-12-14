import Cylinder

/-! The constant-fugacity formula with separate sums over species and sites.
For the Toda interaction take q j = β • α j, with α including the affine root.
All statements allow arbitrary real vectors and repeated labels. -/
open MeasureTheory Matrix
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda

variable {S J R : Type} [Fintype S] [DecidableEq S] [Fintype J] [Fintype R] [DecidableEq R]

def bookTerm (C : Matrix S S ℝ) (a z : ℝ) (n : J → ℝ) (q : J → Field R) (N : ℕ) : ℝ :=
  (a ^ 2 * z) ^ N / N.factorial *
    ∑ j : Fin N → J, (∏ k, n (j k)) *
      ∑ u : Fin N → S, Real.exp (-(∑ k, ∑ l,
        C (u k) (u l) * ⟪q (j k), q (j l)⟫) / 2)

theorem coefficient_eq_bookTerm (C : Matrix S S ℝ) (a z : ℝ) (n : J → ℝ)
    (q : J → Field R) (N : ℕ) :
    coefficient (covariance R C) (activity a n (fun _ _ => z)) (atSites S q) 0 N =
      bookTerm C a z n q N := by
  rw [lattice_coefficient, bookTerm,
      ← (Equiv.arrowProdEquivProdArrow (Fin N) (fun _ => S) (fun _ => J)).symm.sum_comp,
      Fintype.sum_prod_type, Finset.sum_comm, Finset.sum_div, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.sum_div, Finset.mul_sum, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro u _
  simp only [Equiv.arrowProdEquivProdArrow_symm_apply, activity,
    Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin, mul_pow]
  ring

omit [DecidableEq S] in
theorem total_activity (S : Type) [Fintype S] (a z : ℝ) (n : J → ℝ) :
    (∑ p : S × J, activity a n (fun _ _ => z) p) =
      a ^ 2 * (Fintype.card S : ℝ) * z * ∑ j, n j := by
  rw [Fintype.sum_prod_type]
  simp only [activity, ← Finset.sum_mul, ← Finset.mul_sum, Finset.sum_const,
    Finset.card_univ, nsmul_eq_mul]
  ring

theorem partition_bound {D : Type} [Fintype D] [DecidableEq D] (C : Matrix D D ℝ)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) : ‖partition C b q‖ ≤ 1 := by
  have h : ∀ᵐ x ∂free C, ‖weight b q x‖ ≤ 1 := Filter.Eventually.of_forall (bounded_weight hb q)
  simpa [partition] using norm_integral_le_of_norm_le_const h

/-- The lattice sum in the normalization of the book, with the cell area,
multiplicities, factorial and constant term shown explicitly. -/
theorem Cylinder.coulomb_gas_formula (T W : ℕ) (a : ℝ) {z : ℝ} (hz : 0 ≤ z)
    {n : J → ℝ} (hn : ∀ j, 0 ≤ n j) (q : J → Field R) :
    let C := Cylinder.green T W
    let Z := partition (covariance R C) (activity a n (fun _ _ => z))
      (atSites (Cylinder.Site T W) q)
    let s := Real.exp (-(a ^ 2 * (Fintype.card (Cylinder.Site T W) : ℝ) * z * ∑ j, n j)) *
      ∑' N, bookTerm C a z n q N
    (∀ N, 0 ≤ bookTerm C a z n q N) ∧ Summable (fun N => ‖bookTerm C a z n q N‖) ∧
      Z = (s : ℂ) ∧ 0 < s ∧ s ≤ 1 := by
  have hb := activity_nonneg a hn (S := Cylinder.Site T W) (z := fun _ _ => z) (fun _ _ => hz)
  have h := Cylinder.positivity a hn (T := T) (W := W) (z := fun _ _ => z) (fun _ _ => hz) q
  dsimp only at h ⊢
  simp only [gas, coefficient_eq_bookTerm, total_activity] at h
  refine ⟨fun N => (h.1 N).1, h.2.1, h.2.2.1, h.2.2.2, ?_⟩
  have hle := partition_bound (covariance R (Cylinder.green T W)) hb
    (atSites (Cylinder.Site T W) q)
  rwa [h.2.2.1, Complex.norm_real, Real.norm_eq_abs, abs_of_pos h.2.2.2] at hle

end Toda
