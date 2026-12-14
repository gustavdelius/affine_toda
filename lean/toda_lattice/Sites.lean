import Gas
import Mathlib.Analysis.Matrix.Order

/-! The site and component indices are kept separate here to identify
the Gaussian quadratic form with the pair interaction in the book. -/

open MeasureTheory ProbabilityTheory Matrix
open scoped RealInnerProductSpace Kronecker
set_option autoImplicit false
noncomputable section
namespace Toda

variable {S R J M : Type} [Fintype S] [DecidableEq S] [Fintype R] [DecidableEq R]
  [Fintype J] [Fintype M]

def covariance (R : Type) [DecidableEq R] (C : Matrix S S ℝ) : Matrix (S × R) (S × R) ℝ :=
  C ⊗ₖ (1 : Matrix R R ℝ)

omit [Fintype S] [DecidableEq S] in
theorem covariance_psd (R : Type) [Fintype R] [DecidableEq R] {C : Matrix S S ℝ}
    [Finite S] (hC : C.PosSemidef) : (covariance R C).PosSemidef :=
  hC.kronecker PosSemidef.one

def insertAt (u : S) (q : Field R) : Field (S × R) :=
  WithLp.toLp 2 fun p => if p.1 = u then q p.2 else 0

def slice (x : Field (S × R)) (u : S) : Field R :=
  WithLp.toLp 2 fun i => x (u,i)

omit [DecidableEq R] in
theorem vertex_local (u : S) (q : Field R) (x : Field (S × R)) :
    vertex (insertAt u q) x = vertex q (slice x u) := by
  simp [vertex, EuclideanSpace.inner_eq_star_dotProduct, dotProduct, Fintype.sum_prod_type,
    insertAt, slice, ite_mul, Finset.sum_ite_irrel]

theorem pair (C : Matrix S S ℝ) (u v : S) (q r : Field R) :
    (insertAt u q).ofLp ⬝ᵥ (covariance R C) *ᵥ (insertAt v r).ofLp =
      C u v * ⟪q, r⟫ := by
  simp [insertAt, covariance, dotProduct, Matrix.mulVec, Fintype.sum_prod_type,
    Matrix.one_apply, EuclideanSpace.inner_eq_star_dotProduct,
    mul_ite, ite_mul, Finset.sum_ite_irrel, Finset.mul_sum, mul_comm, mul_left_comm]

theorem energy_pairs (C : Matrix S S ℝ) (u : M → S) (q : M → Field R) :
    energy (covariance R C) (∑ i, insertAt (u i) (q i)) =
      ∑ i, ∑ j, C (u i) (u j) * ⟪q i, q j⟫ := by
  simp only [energy, WithLp.ofLp_sum, sum_dotProduct, Matrix.mulVec_sum, dotProduct_sum, pair]
  rw [Finset.sum_comm]

/-- Gaussian moment including the self contractions and repeated sites. -/
theorem lattice_moment {C : Matrix S S ℝ} (hC : C.PosSemidef) (u : M → S) (q : M → Field R) :
    (∫ x, ∏ i, vertex (q i) (slice x (u i)) ∂free (covariance R C)) =
      (Real.exp (-(∑ i, ∑ j, C (u i) (u j) * ⟪q i, q j⟫) / 2) : ℂ) := by
  simp_rw [← vertex_local, ← vertex_sum, gaussian_vertex (covariance_psd R hC),
    boltzmann, energy_pairs]

def atSites (S : Type) [DecidableEq S] (q : J → Field R) (p : S × J) : Field (S × R) :=
  insertAt p.1 (q p.2)

/-- a² nⱼ zᵤⱼ with arbitrary non-negative effective fugacity. -/
def activity (a : ℝ) (n : J → ℝ) (z : S → J → ℝ) (p : S × J) : ℝ :=
  a ^ 2 * n p.2 * z p.1 p.2

omit [Fintype S] [DecidableEq S] [Fintype J] in
theorem activity_nonneg (a : ℝ) {n : J → ℝ} {z : S → J → ℝ}
    (hn : ∀ j, 0 ≤ n j) (hz : ∀ u j, 0 ≤ z u j) (p : S × J) :
    0 ≤ activity a n z p :=
  mul_nonneg (mul_nonneg (sq_nonneg _) (hn _)) (hz _ _)

omit [DecidableEq R] in
theorem lattice_weight (a : ℝ) (n : J → ℝ) (z : S → J → ℝ) (q : J → Field R)
    (x : Field (S × R)) :
    weight (activity a n z) (atSites S q) x =
      Complex.exp (∑ u, ∑ j, (↑(a ^ 2 * n j * z u j) : ℂ) *
        (vertex (q j) (slice x u) - 1)) := by
  simp only [weight, Fintype.sum_prod_type, activity, atSites, vertex_local]

theorem lattice_coefficient (C : Matrix S S ℝ) (b : S × J → ℝ) (q : J → Field R) (N : ℕ) :
    coefficient (covariance R C) b (atSites S q) 0 N =
    (∑ w : Fin N → S × J, (∏ k, b (w k)) *
      Real.exp (-(∑ k, ∑ l, C (w k).1 (w l).1 * ⟪q (w k).2, q (w l).2⟫) / 2)) /
        N.factorial := by
  simp only [coefficient, zero_add, atSites, boltzmann, energy_pairs]


/-- Normal ordering depends on the diagonal at the actual site. -/
def wickFactor (C : Matrix S S ℝ) (u : S) (q : Field R) : ℝ :=
  Real.exp (C u u * ‖q‖ ^ 2 / 2)

def wickFugacity (C : Matrix S S ℝ) (q : J → Field R) (z : S → J → ℝ) (u : S) (j : J) : ℝ :=
  z u j * wickFactor C u (q j)

omit [Fintype S] [DecidableEq S] [DecidableEq R] [Fintype J] in
theorem wick_nonneg (C : Matrix S S ℝ) (q : J → Field R) {z : S → J → ℝ}
    (hz : ∀ u j, 0 ≤ z u j) (u : S) (j : J) : 0 ≤ wickFugacity C q z u j :=
  mul_nonneg (hz _ _) (Real.exp_pos _).le

/-- Erasing an index, rather than a site, retains every pair of distinct
particles at the same lattice site. -/
def wickInteraction [DecidableEq M] (C : Matrix S S ℝ) (u : M → S) (q : M → Field R) : ℝ :=
  Real.exp (-(∑ i, ∑ j ∈ Finset.univ.erase i, C (u i) (u j) * ⟪q i, q j⟫) / 2)

theorem wick_cancel [DecidableEq M] (C : Matrix S S ℝ) (u : M → S) (q : M → Field R) :
    (∏ i, wickFactor C (u i) (q i)) *
      boltzmann (covariance R C) (∑ i, insertAt (u i) (q i)) = wickInteraction C u q := by
  unfold wickFactor boltzmann wickInteraction
  rw [energy_pairs, ← Real.exp_sum, ← Real.exp_add]
  congr 1
  have h : (∑ i, ∑ j ∈ Finset.univ.erase i, C (u i) (u j) * ⟪q i, q j⟫) +
      (∑ i, C (u i) (u i) * ‖q i‖ ^ 2) =
      ∑ i, ∑ j, C (u i) (u j) * ⟪q i, q j⟫ := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [← real_inner_self_eq_norm_sq]
    exact Finset.sum_erase_add _ (fun j => C (u i) (u j) * ⟪q i, q j⟫) (Finset.mem_univ i)
  rw [← Finset.sum_div, ← h]
  ring

theorem wick_coefficient (C : Matrix S S ℝ) (a : ℝ) (n : J → ℝ) (z : S → J → ℝ)
    (q : J → Field R) (N : ℕ) :
    coefficient (covariance R C) (activity a n (wickFugacity C q z)) (atSites S q) 0 N =
    (∑ w : Fin N → S × J, (∏ k, activity a n z (w k)) *
      wickInteraction C (fun k => (w k).1) (fun k => q (w k).2)) / N.factorial := by
  unfold coefficient
  apply congrArg (fun x : ℝ => x / (N.factorial : ℝ))
  apply Finset.sum_congr rfl
  intro w _
  have h (k : Fin N) : activity a n (wickFugacity C q z) (w k) =
      activity a n z (w k) * wickFactor C (w k).1 (q (w k).2) := by
    simp only [activity, wickFugacity, mul_assoc]
  simp_rw [h, Finset.prod_mul_distrib, zero_add, mul_assoc, ← wick_cancel]
  rfl

theorem wick_moment [DecidableEq M] {C : Matrix S S ℝ} (hC : C.PosSemidef)
    (u : M → S) (q : M → Field R) :
    (∫ x, ∏ i, (wickFactor C (u i) (q i) : ℂ) * vertex (q i) (slice x (u i))
      ∂free (covariance R C)) = (wickInteraction C u q : ℂ) := by
  simp_rw [Finset.prod_mul_distrib, ← vertex_local, ← vertex_sum]
  rw [integral_const_mul, gaussian_vertex (covariance_psd R hC), ← wick_cancel,
    Complex.ofReal_mul, Complex.ofReal_prod]

end Toda

