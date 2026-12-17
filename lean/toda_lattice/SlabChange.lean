import SlabTimes
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem response_cross (s : Slab W R) (u p : Field (Index W R)) (t k : ℕ) :
    response u (propagate k p) s =
      ⟪u,propagate (k+duration s) p⟫ - cross (t+k) t p s := by
  induction s generalizing k with
  | nil => simp [response,duration,cross]
  | cons b s ih =>
    obtain ⟨q,l⟩ := b
    have he : ⟪propagate k p,shift q⟫ = ⟪p,propagate k (shift q)⟫ :=
      times_symm _ _ _
    rw [response,he,propagate_comp,ih,duration,cross,
      Nat.dist_eq_sub_of_le (Nat.le_add_right t k),Nat.add_sub_cancel_left,
      Nat.add_assoc t k l,Nat.add_assoc k l]
    ring

def endTerm (u v : Field (Index W R)) (k h : ℕ) (p : Field (Index W R)) :=
  ⟪u,propagate (k-h) p⟫ - ⟪p,propagate h v⟫

theorem slab_head (s : Slab W R) (u v : Field (Index W R)) (p q : Row W R) (k : ℕ) :
    slabLog u v ((p+q,k)::s) =
      slabLog u v ((q,k)::s) + endTerm u v (k+duration s) 0 (shift p) -
        cross 0 0 (shift p) ((q,k)::s) - ‖shift p‖^2/2 := by
  simp only [slabLog,response,pairsLog,endTerm,cross,shift_add,inner_add_right,
    norm_add_sq_real,propagate_add,response_add,Nat.dist_self,propagate_zero,Nat.sub_zero]
  rw [response_cross s u (shift p) 0 k,real_inner_comm v (shift p)]
  ring

theorem slab_change (s : Slab W R) (u v : Field (Index W R)) (p : Row W R) (i : ℕ)
    (hi : i < s.length) :
    slabLog u v (addAt p i s) =
      slabLog u v s + endTerm u v (duration s) (timeAt s i) (shift p) -
        cross 0 (timeAt s i) (shift p) s - ‖shift p‖^2/2 := by
  induction s generalizing i v with
  | nil => simp at hi
  | cons b s ih =>
    obtain ⟨q,k⟩ := b
    cases i with
    | zero => exact slab_head s u v p q k
    | succ i =>
      rw [addAt,slab_cons,ih _ _ (Nat.lt_of_succ_lt_succ hi),slab_cons,duration,timeAt,cross,
        Nat.dist_eq_sub_of_le_right (Nat.zero_le _),Nat.sub_zero,Nat.zero_add,
        show cross k (k+timeAt s i) (shift p) s = cross 0 (timeAt s i) (shift p) s by
          simpa only [Nat.add_zero] using cross_translate s (shift p) 0 (timeAt s i) k,
        endTerm,endTerm,Nat.add_sub_add_left,propagate_comp,propagate_add (k+timeAt s i),inner_add_right]
      ring

end Toda.Cylinder.Sine
