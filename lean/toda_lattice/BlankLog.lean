import SlabExpansion
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

omit [DecidableEq R] [Fintype R] in
theorem duration_blank (k : ℕ) : duration (blank (W := W) (R := R) k) = k := by
  induction k <;> simp_all [blank,duration,Nat.add_comm]

theorem cross_blank (p : Field (Index W R)) (t h k : ℕ) :
    cross t h p (blank k) = 0 := by
  have hz (l : ℕ) : propagate l (0 : Field (Index W R)) = 0 := by
    ext i
    exact mul_zero _
  induction k generalizing t <;> simp_all [blank,cross,shift_zero]

theorem blank_log (u v : Field (Index W R)) (k : ℕ) :
    slabLog u v (blank k) = ⟪u,propagate k v⟫ := by
  induction k generalizing v with
  | zero => simp [blank,slabLog,response,pairsLog,propagate_zero]
  | succ k ih =>
    rw [blank,slab_cons,slab_cons,ih]
    simp [shift_zero,propagate_comp,Nat.add_comm]

variable {T l : ℕ}

def pointMark (x : Site T W) (q : Field R) : Mark W R := (x.1.val,pointShift x.2 q)

def ends (u v : Field (Index W R)) (k : ℕ) (x : Fin l → Site T W) (q : Fin l → Field R) :=
  ∑ i, endTerm u v k (x i).1.val (pointShift (x i).2 (q i))

theorem blank_expansion (u v : Field (Index W R)) (k : ℕ) (x : Fin l → Site T W)
    (q : Fin l → Field R) :
    expansion (blank k) u v (fun i => pointMark (x i) (q i)) =
      ⟪u,propagate k v⟫ + ends u v k x q - openEnergy x q / 2 := by
  simp only [expansion,blank_log,externalTerm,duration_blank,cross_blank,sub_zero]
  rfl

end Toda.Cylinder.Sine
