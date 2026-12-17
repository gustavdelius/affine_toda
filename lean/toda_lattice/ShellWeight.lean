import Minimum
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

variable {R J I : Type} [Fintype R] [Fintype I] [DecidableEq I]

def deficit (f : I → Field R) := (∑ i, ‖f i‖^2) - ‖∑ i, f i‖^2

theorem sum_off (f : I → Field R) :
    (∑ i, ∑ j ∈ univ.erase i, ⟪f i, f j⟫) = -deficit f := by
  have h (i : I) : ∑ j ∈ univ.erase i, ⟪f i, f j⟫ = ⟪f i, ∑ j, f j⟫ - ‖f i‖^2 := by
    rw [inner_sum, ← sum_erase_add _ (fun j => ⟪f i, f j⟫) (mem_univ i),
      real_inner_self_eq_norm_sq,add_sub_cancel_right]
  simp_rw [h]
  rw [sum_sub_distrib,← sum_inner,real_inner_self_eq_norm_sq,deficit,neg_sub]

def loss (f : I → Field R) (E : ℝ) :=
  ∑ i, ∑ j ∈ univ.erase i, E * |⟪f i, f j⟫|

theorem shell_weight (f : I → Field R) (C : I → I → ℝ) {E r : ℝ}
    (hr : 0 < r) (hr' : r ≤ 1)
    (hc : ∀ i j, i ≠ j → |C i j - log (1/r)/(2*π)| ≤ E)
    (hd : 2*(n:ℝ) ≤ deficit f/(4*π)) :
    exp (-(loss f E)/2) * (1/r)^(2*n) ≤
    exp (-(∑ i, ∑ j ∈ univ.erase i, C i j * ⟪f i, f j⟫) / 2) := by
  let t := log (1/r)
  have ht : 0 ≤ t := log_nonneg ((one_le_div hr).mpr hr')
  have he : (∑ i, ∑ j ∈ univ.erase i, C i j * ⟪f i, f j⟫) ≤
      t/(2*π) * (∑ i, ∑ j ∈ univ.erase i, ⟪f i, f j⟫) + loss f E := by
    unfold loss
    rw [mul_sum,← sum_add_distrib]
    refine sum_le_sum fun i _ => ?_
    rw [mul_sum,← sum_add_distrib]
    refine sum_le_sum fun j hj => ?_
    rw [← sub_le_iff_le_add', ← sub_mul]
    refine (le_abs_self _).trans ?_
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (hc i j (mem_erase.mp hj).1.symm) (abs_nonneg _)
  rw [sum_off] at he
  have hp : (1/r)^(2*n) = exp ((2*n:ℕ)*t) := by
    unfold t
    rw [Real.exp_nat_mul, Real.exp_log (show 0 < 1/r by positivity)]
  rw [hp,← exp_add,exp_le_exp]
  push_cast
  have h := mul_le_mul_of_nonneg_right hd ht
  rw [show deficit f/(4*π)*t = -(t/(2*π) * -deficit f)/2 by ring] at h
  linarith

variable [Fintype J]

theorem density_shell (g : GasData J R 0) (j : Fin (n+1) → J)
    (C : Pairs (n+1) 0) {E r : ℝ} (hr : 0 < r) (hr' : r ≤ 1)
    (hc : ∀ i l, i ≠ l → |C (.inl i) (.inl l) - log (1/r)/(2*π)| ≤ E)
    (hd : 2*(n:ℝ) ≤ deficit (g.charge ∘ j)/(4*π)) :
    (g.coeff j * exp (-(loss (g.charges j) E)/2)) * (1/r)^(2*n) ≤ g.density C := by
  have h : deficit (g.charges j) = deficit (g.charge ∘ j) := by
    simp [deficit,Labels,Fintype.sum_sum_type,GasData.charges]
  have hc' (i l : Labels (n+1) 0) (hil : i ≠ l) : |C i l - log (1/r)/(2*π)| ≤ E := by
    rcases i with i|i
    · rcases l with l|l
      · exact hc i l (fun e => hil (congrArg Sum.inl e))
      · exact Fin.elim0 l
    · exact Fin.elim0 i
  have hn (l : Fin (n+1) → J) : 0 ≤ g.coeff l :=
    div_nonneg (prod_nonneg fun _ _ => g.nonneg _) (by positivity)
  rw [← g.moment_one,mul_assoc,GasData.moment]
  simp only [Real.rpow_one]
  refine le_trans (mul_le_mul_of_nonneg_left (shell_weight (g.charges j) C hr hr' hc'
    (by rw [h]; exact hd)) (hn j)) ?_
  exact single_le_sum (f := fun l => g.coeff l * g.weightAt l C)
    (fun l _ => mul_nonneg (hn l) (exp_pos _).le) (mem_univ j)

end Toda.Cluster.Shell
