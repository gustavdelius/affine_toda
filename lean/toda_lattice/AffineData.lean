import RootThreshold
open Real Finset
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype R] {α : J → Field R}

variable [DecidableEq J] [Fintype J] {m : Multiset J}

omit [Fintype R] in
theorem total_count (α : J → Field R) (s : Multiset J) :
    ∑ i, (s.count i : ℝ) • α i = total α s := by
  induction s using Multiset.induction_on with
  | empty => simp [total]
  | cons j s ih =>
    simp only [Multiset.count_cons,Nat.cast_add,add_smul,sum_add_distrib,ih]
    simp [total,ite_smul,add_comm]

omit [Fintype R] in
theorem marks_of_delete (hs : 2 ≤ m.card) (hf : ∀ i, i ∈ m) (hz : total α m = 0)
    {o : J} (hd : LinearIndepOn ℝ α {i | i ≠ o}) : AffineMarks α m := by
  refine ⟨hs,hf,hz,?_⟩
  intro s h
  let c : ℝ := s.count o / (m.count o : ℝ)
  let f := fun i => (s.count i : ℝ) - c * m.count i
  have hp : 0 < (m.count o : ℝ) := by exact_mod_cast Multiset.count_pos.mpr (hf o)
  have ho : f o = 0 := sub_eq_zero.mpr (div_mul_cancel₀ _ hp.ne').symm
  have hu : ∑ i ∈ univ.erase o, f i • α i = 0 := by
    have he := sum_erase_add univ (fun i => f i • α i) (mem_univ o)
    rw [ho,zero_smul,add_zero] at he
    rw [he]
    simp only [f,sub_smul,mul_smul,sum_sub_distrib,← Finset.smul_sum,total_count,h,hz,
      smul_zero,sub_zero]
  refine ⟨c,fun i => sub_eq_zero.mp ?_⟩
  by_cases e : i = o
  · subst i; exact ho
  exact linearIndepOn_iff'.mp hd _ f (fun j hj => (mem_erase.mp hj).1)
    hu i (mem_erase.mpr ⟨e,mem_univ i⟩)

omit [Fintype J] in
/-- Any long node has a neighbour whose scalar product is at most −1. -/
theorem edge_of_marks (hm : AffineMarks α m) (hi : LongIntegral α) {i : J}
    (hl : ‖α i‖^2 = 2) : ∃ j, ⟪α i, α j⟫ ≤ -1 := by
  obtain ⟨s,hs⟩ := Multiset.exists_cons_of_mem (hm.full i)
  have hz := hm.balance
  rw [hs,show total α (i ::ₘ s) = α i + total α s by simp [total]] at hz
  by_contra! hn
  have h (j : J) : 0 ≤ ⟪α i, α j⟫ := by
    obtain ⟨z,he⟩ := hi i hl j
    have ht : (-1:ℝ) < z := he ▸ hn j
    have h' : -1 < z := by exact_mod_cast ht
    rw [he]
    exact_mod_cast (show 0 ≤ z by omega)
  have ht : 0 ≤ ⟪α i, total α s⟫ := by
    clear hz hs
    induction s using Multiset.induction_on with
    | empty => simp [total]
    | cons j s ih =>
      rw [show total α (j ::ₘ s) = α j + total α s by simp [total],inner_add_right]
      exact add_nonneg (h j) ih
  have he := congrArg (fun y => ⟪α i, y⟫) hz
  simp only [inner_add_right,inner_zero_right,real_inner_self_eq_norm_sq,hl] at he
  linarith

end Toda.Cluster
