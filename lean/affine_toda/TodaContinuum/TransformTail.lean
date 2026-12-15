module

public import TodaContinuum.Transform

/-! Passing an entrywise exponential remainder through a fixed similarity. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {V : ℝ → ι → ι → ℂ}
  {A B : Matrix ι ι ℂ} {z : ℂ} {k : ι → ℂ}

omit [DecidableEq ι] in
theorem entry_bound (A B : Matrix ι ι ℂ) {F : Matrix ι ι ℂ} {r : ℝ}
    (h : ∀ i j, ‖F i j‖ ≤ r) (i j : ι) :
    ‖(A * F * B) i j‖ ≤ (∑ t, ∑ s, ‖A i s‖ * ‖B t j‖) * r := by
  simp only [Matrix.mul_apply,Finset.sum_mul]
  refine norm_sum_le_of_le _ fun t _ => norm_sum_le_of_le _ fun s _ => ?_
  rw [norm_mul,norm_mul,mul_right_comm]
  exact mul_le_mul_of_nonneg_left (h s t) (by positivity)

theorem exponential {F : Matrix ι ι ℂ}
    (e : ∃ C d : ℝ, 0 ≤ C ∧ 0 < d ∧ ∀ᶠ x in atBot,
      ∀ i j, ‖V x i j - F i j‖ ≤ C * Real.exp (d*x))
    (diag : A * F * B = diagonal (fun i => z + k i ^ 2)) :
    Exponential (change A B V) z k := by
  obtain ⟨C,d,hc,hd,ev⟩ := e
  let R (i : ι) := ∑ j, ∑ t, ∑ s, ‖A i s‖ * ‖B t j‖
  have p (i) : 0 ≤ R i := by unfold R; positivity
  refine ⟨(∑ i, R i)*C,d,mul_nonneg (Finset.sum_nonneg (fun i _ => p i)) hc,hd,?_⟩
  filter_upwards [ev] with x hx
  intro i
  have eq (j) : remainder (change A B V) z k x i j =
      (A * (Matrix.of (V x) - F) * B) i j := by
    rw [Matrix.mul_sub,Matrix.sub_mul,diag,Matrix.sub_apply,diagonal_apply]
    by_cases e : i = j <;> simp [remainder,change,e]
  rw [mul_assoc]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right
    (Finset.single_le_sum (f := R) (fun i _ => p i) (Finset.mem_univ i)) (by positivity))
  unfold R
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro j _
  rw [eq]
  exact entry_bound A B hx i j

end Toda.Modal
