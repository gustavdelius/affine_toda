module

public import TodaResolvent.PaisGronwall

/-! A small residual of a sampled reference wave suffices, with explicit
constants. Transpose and reverse the ordering for the right frame. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Finset
variable {I C : Type*} [Fintype I] [DecidableEq I] {x : I → ℝ}
    {K : Matrix I I ℂ} {p q : I → ℝ} {ε M : ℝ}

theorem stability {Y Y₀ A : Matrix I C ℂ}
    (hs : ∀ i j, x i ≤ x j → K i j = 0) (hb : ∀ i j, ‖K i j‖ ≤ p i * q j)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i) (he : 0 ≤ ε)
    (hm : ∑ j, p j * q j ≤ M) (hy : (1+K)*Y = A)
    (hr : ∀ i b, ‖((1+K)*Y₀ - A : Matrix I C ℂ) i b‖ ≤ p i * ε) (i : I) (b : C) :
    ‖Y₀ i b - Y i b‖ ≤ p i * (ε * Real.exp M) := by
  let e := fun j => ‖Y₀ j b - Y j b‖
  have ineq (j) : e j ≤ p j * (ε + ∑ l ∈ earlier x j, q l * e l) := by
    let W := fun l => K j l * (Y₀ l b - Y l b)
    have cut : ∑ l, W l = ∑ l ∈ earlier x j, W l := by
      refine (sum_subset (subset_univ _) ?_).symm
      intro l _ hl
      simp only [earlier, mem_filter, mem_univ, true_and, not_lt] at hl
      simp [W,hs j l hl]
    have eq : Y₀ j b - Y j b = ((1+K)*Y₀ - A : Matrix I C ℂ) j b - ∑ l ∈ earlier x j, W l := by
      rw [← hy, ← Matrix.mul_sub, Matrix.add_mul, Matrix.one_mul, Matrix.add_apply,
        Matrix.mul_apply, ← cut]
      simp only [W, Matrix.sub_apply, add_sub_cancel_right]
    unfold e
    rw [eq, mul_add, Finset.mul_sum]
    refine (norm_sub_le _ _).trans (add_le_add (hr j b) ((norm_sum_le _ _).trans ?_))
    refine sum_le_sum fun l _ => ?_
    unfold W
    rw [norm_mul, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (hb _ _) (norm_nonneg _)
  exact (gronwall x hp hq he ineq i).trans (mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr hm) he) (hp _))

end Toda.Pais
