import ShellWeight
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

variable {R J : Type} [Fintype R] {α : J → Field R} {β : ℝ}

theorem enumerate_word (α : J → Field R) (s : Multiset J) :
    ∃ (l : ℕ) (j : Fin l → J), s.card = l ∧
      squares α s = ∑ i, ‖α (j i)‖^2 ∧ total α s = ∑ i, α (j i) := by
  induction s using Multiset.induction_on with
  | empty => exact ⟨0,Fin.elim0,by simp [squares,total]⟩
  | cons x s ih =>
    obtain ⟨l,j,hc,ha,hb⟩ := ih
    refine ⟨l+1,Fin.cons x j,by simp [hc],?_,?_⟩
    · rw [Fin.sum_univ_succ]
      simpa [squares] using ha
    rw [Fin.sum_univ_succ]
    simpa [total] using hb

theorem collapse_word [Fintype J] (hn : ∀ i, ‖α i‖^2 ≤ 2) {u v : J}
    (he : ⟪α u, α v⟫ ≤ -1) (hβ : uv α ≤ β^2) :
    ∃ (n : ℕ) (j : Fin (n+1) → J), 1 ≤ n ∧
      2*(n:ℝ) ≤ deficit ((fun i => β • α i) ∘ j)/(4*π) := by
  obtain ⟨s,hs,hp,hu⟩ := uv_minimum hn he
  obtain ⟨l,j,hc,ha,hb⟩ := enumerate_word α s
  cases l with
  | zero => omega
  | succ n =>
    refine ⟨n,j,by omega,?_⟩
    have hd : deficit ((fun i => β • α i) ∘ j) = β^2 * rootDeficit α s := by
      simp only [deficit,Function.comp_apply,rootDeficit,ha,hb,norm_smul,Real.norm_eq_abs,
        mul_pow,sq_abs,← mul_sum,← Finset.smul_sum,mul_sub]
    rw [hd,le_div_iff₀ (by positivity)]
    rw [hu,ratioAt,div_le_iff₀ hp,hc] at hβ
    push_cast at hβ
    linarith

end Toda.Cluster.Shell
