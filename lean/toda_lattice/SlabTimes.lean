import SlabDeriv
import ImageWick
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem shift_add (p q : Row W R) : shift (p+q) = shift p + shift q := by
  rw [shift,map_add]
  ext j
  exact mul_add _ _ _

theorem shift_zero : shift (0 : Row W R) = 0 := by
  rw [shift,map_zero]
  ext j
  exact mul_zero _

omit [DecidableEq R] [Fintype R] in
theorem propagate_zero (v : Field (Index W R)) : propagate 0 v = v := by
  ext j
  change r j ^ 0 * v j = v j
  rw [pow_zero,one_mul]

omit [DecidableEq R] [Fintype R] in
theorem propagate_comp (h k : ℕ) (v : Field (Index W R)) :
    propagate h (propagate k v) = propagate (k+h) v := by
  ext j
  change r j ^ h * (r j ^ k * v j) = r j ^ (k+h) * v j
  rw [add_comm,pow_add,mul_assoc]

omit [DecidableEq R] in
theorem propagate_symm (h : ℕ) (p q : Field (Index W R)) :
    ⟪p,propagate h q⟫ = ⟪q,propagate h p⟫ := by
  rw [real_inner_comm]
  exact times_symm _ _ _

def timeAt : Slab W R → ℕ → ℕ
  | [], _ => 0
  | _::_, 0 => 0
  | (_,k)::s, i+1 => k + timeAt s i

omit [DecidableEq R] [Fintype R] in
theorem timeAt_le (s : Slab W R) (i : ℕ) : timeAt s i ≤ duration s := by
  induction s generalizing i with
  | nil => simp [timeAt]
  | cons b s ih =>
    obtain ⟨q,k⟩ := b
    cases i with
    | zero => exact Nat.zero_le _
    | succ i => exact Nat.add_le_add_left (ih i) k

omit [DecidableEq R] [Fintype R] in
theorem duration_add (s : Slab W R) (p : Row W R) (i : ℕ) :
    duration (addAt p i s) = duration s := by
  induction s generalizing i with
  | nil => simp [addAt]
  | cons b s ih =>
    obtain ⟨q,k⟩ := b
    cases i <;> simp [addAt,duration,ih]

def cross (t h : ℕ) (p : Field (Index W R)) : Slab W R → ℝ
  | [] => 0
  | (q,k)::s => ⟪p,propagate (Nat.dist h t) (shift q)⟫ + cross (t+k) h p s

theorem cross_translate (s : Slab W R) (p : Field (Index W R)) (t h k : ℕ) :
    cross (k+t) (k+h) p s = cross t h p s := by
  induction s generalizing t with
  | nil => rfl
  | cons b s ih =>
    obtain ⟨q,l⟩ := b
    rw [cross,cross,Nat.add_assoc,ih,Nat.dist_add_add_left]

theorem cross_add (s : Slab W R) (q : Row W R) (p : Field (Index W R)) (t h i : ℕ)
    (hi : i < s.length) :
    cross t h p (addAt q i s) =
      cross t h p s + ⟪p,propagate (Nat.dist h (t + timeAt s i)) (shift q)⟫ := by
  induction s generalizing t i with
  | nil => simp at hi
  | cons b s ih =>
    obtain ⟨v,k⟩ := b
    cases i with
    | zero =>
      rw [addAt,cross,cross,shift_add,propagate_add,inner_add_right,timeAt,add_zero]
      ring
    | succ i =>
      rw [addAt,cross,cross,ih _ _ (Nat.lt_of_succ_lt_succ hi),timeAt,Nat.add_assoc,add_assoc]

end Toda.Cylinder.Sine
