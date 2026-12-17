import Minimum
open Real Finset
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype R] {α : J → Field R}

/-- The affine marks as a multiset. Deleting any one node leaves an
independent family, so every neutral combination lies on the marks line. -/
structure AffineMarks [DecidableEq J] (α : J → Field R) (m : Multiset J) : Prop where
  size : 2 ≤ m.card
  full : ∀ j, j ∈ m
  balance : total α m = 0
  line : ∀ (s : Multiset J), total α s = 0 → ∃ c : ℝ, ∀ j,
    (s.count j : ℝ) = c * m.count j

def LongWord (α : J → Field R) (s : Multiset J) := ∀ i ∈ s, ‖α i‖^2 = 2

def LongIntegral (α : J → Field R) :=
  ∀ i, ‖α i‖^2 = 2 → ∀ j, ∃ n : ℤ, ⟪α i, α j⟫ = n

theorem long_sum (hi : LongIntegral α) {i : J} (h : ‖α i‖^2 = 2) (s : Multiset J) :
    ∃ z : ℤ, ⟪α i, total α s⟫ = z := by
  induction s using Multiset.induction_on with
  | empty => exact ⟨0,by simp [total]⟩
  | cons j s ih =>
    obtain ⟨z,hz⟩ := ih
    obtain ⟨w,hw⟩ := hi i h j
    refine ⟨w+z,?_⟩
    rw [show total α (j ::ₘ s) = α j + total α s by simp [total],
      inner_add_right,hw,hz,Int.cast_add]

theorem long_even (hi : LongIntegral α) {s : Multiset J} (hs : LongWord α s) (v : Multiset J) :
    ∃ z : ℤ, ‖total α s + total α v‖^2 = ‖total α v‖^2 + 2*z := by
  induction s using Multiset.induction_on with
  | empty => exact ⟨0,by simp [total]⟩
  | cons j s ih =>
    have h := hs j (by simp)
    obtain ⟨z,hz⟩ := ih (fun k hk => hs k (Multiset.mem_cons_of_mem hk))
    obtain ⟨w,hw⟩ := long_sum hi h (s+v)
    rw [show total α (s+v) = total α s + total α v by simp [total]] at hw
    refine ⟨z+w+1,?_⟩
    rw [show total α (j ::ₘ s) = α j + total α s by simp [total],add_assoc,
      norm_add_sq_real,h,hw,hz]
    push_cast
    ring

theorem long_nonzero (hi : LongIntegral α) {s : Multiset J} (hs : LongWord α s)
    (hne : total α s ≠ 0) : 2 ≤ ‖total α s‖^2 := by
  obtain ⟨z,hz⟩ := long_even hi hs 0
  rw [show total α 0 = 0 by simp [total],add_zero,norm_zero] at hz
  have h : 0 < (z : ℝ) := by nlinarith [sq_pos_of_pos (norm_pos_iff.mpr hne)]
  have h' : 0 < z := by exact_mod_cast h
  have hl : (1:ℝ) ≤ z := by exact_mod_cast (show 1 ≤ z by omega)
  linarith

theorem one_short (hi : LongIntegral α) {s : Multiset J} (hs : LongWord α s)
    {j : J} (hj : ‖α j‖^2 ≤ 1) : ‖α j‖^2 ≤ ‖total α (j ::ₘ s)‖^2 := by
  obtain ⟨z,hz⟩ := long_even hi hs {j}
  rw [show total α {j} = α j by simp [total],add_comm] at hz
  rw [show total α (j ::ₘ s) = α j + total α s by simp [total]]
  have h : (-1:ℝ) < z := by linarith [sq_nonneg ‖α j + total α s‖]
  have h' : -1 < z := by exact_mod_cast h
  have hl : (0:ℝ) ≤ z := by exact_mod_cast (show 0 ≤ z by omega)
  linarith

theorem long_squares {s : Multiset J} (hs : LongWord α s) : squares α s = 2*s.card := by
  induction s using Multiset.induction_on with
  | empty => simp [squares]
  | cons j s ih =>
    have h := ih (fun k hk => hs k (Multiset.mem_cons_of_mem hk))
    rw [show squares α (j ::ₘ s) = ‖α j‖^2 + squares α s by simp [squares],h,
      hs j (by simp),Multiset.card_cons]
    push_cast
    ring

theorem short_squares (h : ∀ j, ‖α j‖^2 = 2 ∨ ‖α j‖^2 ≤ 1) {s : Multiset J}
    (hs : ¬ LongWord α s) : squares α s ≤ 2*s.card - 1 := by
  unfold LongWord at hs
  push Not at hs
  obtain ⟨j,hj,hne⟩ := hs
  obtain ⟨t,rfl⟩ := Multiset.exists_cons_of_mem hj
  clear hj
  have hu : squares α t ≤ 2*t.card := by
    induction t using Multiset.induction_on with
    | empty => simp [squares]
    | cons i t ih =>
      rw [show squares α (i ::ₘ t) = ‖α i‖^2 + squares α t by simp [squares],Multiset.card_cons]
      push_cast
      rcases h i with hi|hi <;> linarith
  rw [show squares α (j ::ₘ t) = ‖α j‖^2 + squares α t by simp [squares],Multiset.card_cons]
  push_cast
  linarith [(h j).resolve_left hne]

end Toda.Cluster
