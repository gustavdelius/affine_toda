import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic.Linarith
open Matrix Finset
open scoped RealInnerProductSpace
noncomputable section
set_option autoImplicit false
namespace Toda.Newton

variable {S : Type} [Fintype S] [DecidableEq S] {L : Matrix S S ℝ}

/-- Dirichlet conductance matrix. Missing mass corresponds to killing. -/
structure Network (L : Matrix S S ℝ) : Prop where
  pd : L.PosDef
  off : ∀ i j, i ≠ j → L i j ≤ 0
  rows : ∀ i, 0 ≤ ∑ j, L i j

theorem comparison (h : Network L) {x : S → ℝ}
    (hx : ∀ i, x i < 0 → 0 ≤ (L *ᵥ x) i) : ∀ i, 0 ≤ x i := by
  let y : S → ℝ := fun i => min (x i) 0
  have hy : y = 0 := by
    by_contra hn
    have hp : 0 < y ⬝ᵥ L *ᵥ y := by simpa using h.pd.dotProduct_mulVec_pos hn
    apply hp.not_ge
    apply sum_nonpos
    intro i _
    by_cases hi : x i < 0
    · apply mul_nonpos_of_nonpos_of_nonneg (min_le_right _ _)
      apply (hx i hi).trans
      apply sum_le_sum
      intro j _
      by_cases he : i = j
      · subst j
        simp [y, min_eq_left hi.le]
      · exact mul_le_mul_of_nonpos_left (min_le_left _ _) (h.off i j he)
    · simp [y, min_eq_right (not_lt.mp hi)]
  intro i
  have hi := congrFun hy i
  exact le_trans (show 0 ≤ y i from ge_of_eq hi) (min_le_left _ _)

def system (L : Matrix S S ℝ) (B : Finset S) : Matrix S S ℝ :=
  Matrix.of fun i => if i ∈ B then L i else (1 : Matrix S S ℝ) i

theorem system_apply (B : Finset S) (x : S → ℝ) (i : S) :
    (system L B *ᵥ x) i = if i ∈ B then (L *ᵥ x) i else x i := by
  by_cases hi : i ∈ B
  · simp [system, mulVec, hi]
  · simpa [system, mulVec, hi] using congrFun (one_mulVec x) i

theorem system_mono (h : Network L) (B : Finset S) {x y : S → ℝ}
    (hle : system L B *ᵥ x ≤ system L B *ᵥ y) : x ≤ y := by
  have he : ∀ i, 0 ≤ (y - x) i := by
    apply comparison h
    intro i hi
    have hh := hle i
    rw [system_apply, system_apply] at hh
    rw [Pi.sub_apply] at hi
    rw [mulVec_sub, Pi.sub_apply]
    split at hh
    · exact sub_nonneg.mpr hh
    · exact False.elim (hi.not_ge (sub_nonneg.mpr hh))
  exact fun i => sub_nonneg.mp (he i)

theorem solve (h : Network L) (B : Finset S) :
    system L B * (system L B)⁻¹ = 1 := by
  apply Matrix.mul_nonsing_inv
  rw [← Matrix.isUnit_iff_isUnit_det, ← Matrix.mulVec_injective_iff_isUnit]
  exact fun _ _ he => le_antisymm (system_mono h B he.le) (system_mono h B he.ge)

/-- Killed first-exit probabilities via the finite Dirichlet problem.
Each column solves Lf = 0 inside B, f = δ_y outside. -/
def mu (L : Matrix S S ℝ) (B : Finset S) (s y : S) : ℝ :=
  if y ∈ B then 0 else (system L B)⁻¹ s y

theorem exit_eq (h : Network L) (B : Finset S) (y i : S) :
    (system L B *ᵥ (fun s => mu L B s y)) i =
      if i ∈ B then 0 else if i = y then 1 else 0 := by
  by_cases hy : y ∈ B
  · by_cases hi : i = y
    · subst i; simp [mu, mulVec, dotProduct, hy]
    · simp [mu, mulVec, dotProduct, hy, hi]
  · have hh := congrArg (fun A : Matrix S S ℝ => A i y) (solve h B)
    change (system L B * (system L B)⁻¹) i y = (1 : Matrix S S ℝ) i y at hh
    simp only [Matrix.mul_apply, Matrix.one_apply] at hh
    simp only [mu, hy, ite_false, mulVec, dotProduct, hh]
    split_ifs <;> simp_all

theorem exit_nonneg (h : Network L) (B : Finset S) (s y : S) : 0 ≤ mu L B s y := by
  suffices (0 : S → ℝ) ≤ (fun i => mu L B i y) from this s
  apply system_mono h B
  intro i
  rw [mulVec_zero, Pi.zero_apply, exit_eq h]
  split_ifs <;> norm_num

theorem exit_unique (h : Network L) (B : Finset S) (x : S → ℝ)
    (hx : ∀ i ∈ B, (L *ᵥ x) i = 0) (s : S) :
    ∑ y, mu L B s y * x y = x s := by
  have hunit : IsUnit (system L B) := Matrix.mulVec_injective_iff_isUnit.mp
    (fun _ _ he => le_antisymm (system_mono h B he.le) (system_mono h B he.ge))
  have he : (system L B)⁻¹ *ᵥ (system L B *ᵥ x) = x := by
    rw [mulVec_mulVec, nonsing_inv_mul _ ((isUnit_iff_isUnit_det _).mp hunit), one_mulVec]
  refine Eq.trans ?_ (congrFun he s)
  apply sum_congr rfl
  intro i _
  rw [system_apply]
  by_cases hi : i ∈ B
  · simp [mu, hi, hx i hi]
  · simp [mu, hi]

theorem exit_dominated (h : Network L) (B : Finset S) (x : S → ℝ)
    (hx : ∀ i ∈ B, 0 ≤ (L *ᵥ x) i) (s : S) :
    ∑ y, mu L B s y * x y ≤ x s := by
  let z : S → ℝ := (system L B)⁻¹ *ᵥ (fun i => if i ∈ B then 0 else x i)
  have hz : z ≤ x := by
    apply system_mono h B
    unfold z
    rw [mulVec_mulVec, solve h, one_mulVec]
    intro i
    rw [system_apply]
    dsimp only
    split
    · exact hx i ‹_›
    · exact le_rfl
  refine le_trans (le_of_eq ?_) (hz s)
  apply sum_congr rfl
  intro i _
  by_cases hi : i ∈ B <;> simp [mu, hi]

theorem exit_mass (h : Network L) (B : Finset S) (s : S) : ∑ y, mu L B s y ≤ 1 := by
  simpa using exit_dominated h B (fun _ => 1)
    (fun i _ => by simpa [mulVec, dotProduct] using h.rows i) s

theorem green_column (h : Network L) (y i : S) :
    (L *ᵥ (fun s => L⁻¹ s y)) i = if i = y then 1 else 0 := by
  have hh := congrArg (fun A : Matrix S S ℝ => A i y)
    (mul_nonsing_inv _ ((isUnit_iff_isUnit_det _).mp h.pd.isUnit))
  change (L * L⁻¹) i y = (1 : Matrix S S ℝ) i y at hh
  simpa [mulVec, dotProduct, Matrix.mul_apply, Matrix.one_apply] using hh

theorem green_nonneg (h : Network L) (s y : S) : 0 ≤ L⁻¹ s y :=
  comparison h (x := fun i => L⁻¹ i y)
    (fun i _ => by rw [green_column h]; split <;> norm_num) s

theorem green_symm (h : Network L) (x y : S) : L⁻¹ x y = L⁻¹ y x := by
  simpa using h.pd.inv.isHermitian.apply y x

theorem mean_green (h : Network L) (B : Finset S) (s y : S) (hy : y ∉ B) :
    ∑ x, mu L B s x * L⁻¹ x y = L⁻¹ s y :=
  exit_unique h B _ (fun i hi => by
    rw [green_column h, ite_eq_right (show i ≠ y from fun he => hy (he ▸ hi))]) s

end Toda.Newton
