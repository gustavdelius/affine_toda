import SlabChange
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

abbrev Mark (W : ℕ) (R : Type) := ℕ × Field (Index W R)

def coupling (a b : Mark W R) := ⟪a.2,propagate (Nat.dist a.1 b.1) b.2⟫

omit [DecidableEq R] in
theorem coupling_symm (a b : Mark W R) : coupling a b = coupling b a := by
  rw [coupling,coupling,Nat.dist_comm,propagate_symm]

omit [DecidableEq R] in
theorem coupling_self (a : Mark W R) : coupling a a = ‖a.2‖^2 := by
  rw [coupling,Nat.dist_self,propagate_zero,real_inner_self_eq_norm_sq]

variable {l : ℕ}

def externalTerm (s : Slab W R) (u v : Field (Index W R)) (a : Mark W R) :=
  endTerm u v (duration s) a.1 a.2 - cross 0 a.1 a.2 s

def expansion (s : Slab W R) (u v : Field (Index W R)) (a : Fin l → Mark W R) :=
  slabLog u v s + (∑ i, externalTerm s u v (a i)) - (∑ i, ∑ j, coupling (a i) (a j)) / 2

theorem external_add (s : Slab W R) (u v : Field (Index W R)) (q : Row W R)
    (i : ℕ) (hi : i < s.length) (a : Mark W R) :
    externalTerm (addAt q i s) u v a =
      externalTerm s u v a - coupling a (timeAt s i,shift q) := by
  rw [externalTerm,duration_add,cross_add _ _ _ _ _ _ hi,Nat.zero_add,externalTerm,coupling]
  dsimp only
  ring

/-- Start with an arbitrary background slab. The first additional mark can
be absorbed into that slab, including when another mark uses the same half row. -/
theorem expansion_step (s : Slab W R) (u v : Field (Index W R)) (q : Row W R)
    (i : ℕ) (hi : i < s.length) (a : Fin (l+1) → Mark W R)
    (ha : a 0 = (timeAt s i,shift q)) :
    expansion s u v a = expansion (addAt q i s) u v (fun j => a j.succ) := by
  simp only [expansion,Fin.sum_univ_succ,Finset.sum_add_distrib,
    external_add s u v q i hi,Finset.sum_sub_distrib,slab_change s u v q i hi]
  rw [coupling_self]
  simp_rw [fun j : Fin l => coupling_symm (a 0) (a j.succ)]
  rw [ha,externalTerm]
  dsimp only
  ring

end Toda.Cylinder.Sine
