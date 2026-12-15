import SlabTimes
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

open Finset
variable {T : ℕ}

def copies (k t : ℕ) : ℝ :=
  (if t < k then 1 else 0) + (if t < k+1 then 1 else 0) - (if t < 1 then 1 else 0)

theorem copies_eq (k t : ℕ) :
    copies k t = (if t < k then 1 else 0) + (if 0 < t ∧ t ≤ k then 1 else 0) := by
  unfold copies
  split_ifs <;> norm_num <;> omega

theorem copies_range (k t : ℕ) : 0 ≤ copies k t ∧ copies k t ≤ 2 := by
  rw [copies_eq]
  split_ifs <;> norm_num

theorem copies_out {k t : ℕ} (ht : k < t) : copies k t = 0 := by
  rw [copies_eq,ite_eq_right (not_lt.mpr ht.le),ite_eq_right (fun h => ht.not_ge h.2),add_zero]

theorem copies_in {k t : ℕ} (ht : t < k) (hp : 0 < t) : copies k t = 2 := by
  rw [copies_eq,ite_eq_left ht,ite_eq_left ⟨hp,ht.le⟩]
  norm_num

def RowCount (s : Slab W R) (k T : ℕ) : Prop :=
  ∀ f : ℕ → ℝ, ∑ i ∈ range s.length, f (timeAt s i) =
    ∑ t : Time T, copies k t.val * f t.val

omit [Fintype R] [DecidableEq R] in
theorem same_times (s : Slab W R) (p : Row W R) (i : ℕ) :
    (addAt p i s).length = s.length ∧ timeAt (addAt p i s) = timeAt s := by
  induction s generalizing i with
  | nil => simp [addAt]
  | cons b s ih =>
    obtain ⟨q,k⟩ := b
    cases i with
    | zero =>
      refine ⟨rfl,?_⟩
      funext j
      cases j <;> rfl
    | succ i =>
      rw [addAt]
      refine ⟨by simp only [List.length_cons,(ih i).1],?_⟩
      funext j
      cases j <;> simp only [timeAt,(ih i).2]

omit [Fintype R] [DecidableEq R] in
theorem count_add {s : Slab W R} {k : ℕ} (hs : RowCount s k T) (p : Row W R) (i : ℕ) :
    RowCount (addAt p i s) k T := by
  intro f
  rw [(same_times s p i).1,(same_times s p i).2,hs f]

omit [Fintype R] [DecidableEq R] in
theorem count_steps (k : ℕ) (f : ℕ → ℝ) :
    ∑ i ∈ range (blank (W := W) (R := R) k).length, f (timeAt (blank (W := W) (R := R) k) i) =
      ∑ r ∈ range k, (f r + f (r+1)) := by
  induction k generalizing f with
  | zero => simp [blank]
  | succ k ih =>
    simp only [blank,List.length_cons]
    rw [sum_range_succ',sum_range_succ',sum_range_succ' (fun r => f r + f (r+1))]
    simp only [timeAt,Nat.add_zero,zero_add]
    have he := ih (fun t => f (1+t))
    rw [he]
    simp only [Nat.add_comm 1]
    ring

theorem count_truncate (f : ℕ → ℝ) {k n : ℕ} (h : k ≤ n) :
    ∑ t ∈ range n, (if t < k then (1:ℝ) else 0) * f t = ∑ t ∈ range k, f t := by
  rw [← sum_subset (range_mono h) (f := fun t => (if t < k then (1:ℝ) else 0) * f t)
    (fun t _ ht => by rw [ite_eq_right (mt mem_range.mpr ht),zero_mul])]
  exact sum_congr rfl fun t ht => by rw [ite_eq_left (mem_range.mp ht),one_mul]

omit [Fintype R] [DecidableEq R] in
theorem count_blank {k : ℕ} (hk : k ≤ T) : RowCount (blank (W := W) (R := R) k) k T := by
  intro f
  rw [count_steps,Fin.sum_univ_eq_sum_range (fun t => copies k t * f t)]
  simp only [copies,sub_mul,add_mul,sum_sub_distrib,sum_add_distrib]
  rw [count_truncate f (hk.trans (Nat.le_succ T)),count_truncate f (Nat.succ_le_succ hk),
    count_truncate f (Nat.succ_le_succ (Nat.zero_le T)),sum_range_succ' f k,sum_range_one]
  ring

end Toda.Cylinder.Sine
