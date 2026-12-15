import HalfInsertion
import SlabMatrix
open Toda.NN Toda.OS Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (m : Mesh 1 L) (g : GasData J R 0)

def addAt {W : ℕ} (p : Row W R) : ℕ → Slab W R → Slab W R
  | _, [] => []
  | 0, (q,k)::s => (p+q,k)::s
  | i+1, b::s => b :: addAt p i s

def slab (z : ℂ) : Slab m.W R → (States m.W R →L[ℂ] States m.W R)
  | [] => 1
  | (q,k)::s => slab z s * (reference m R ^ k) * halfInsert m g q z

theorem slab_zero (s : Slab m.W R) : slab m g 0 s = insertedRows m s := by
  induction s with
  | nil => rfl
  | cons a s ih =>
    obtain ⟨q,k⟩ := a
    rw [slab,ih,half_zero,insertedRows]

def markSum {E : Type} [AddCommMonoid E] [Module ℂ E] (f : Slab m.W R → E)
    (s : Slab m.W R) :=
  ∑ i ∈ Finset.range s.length, ∑ j,
    (rowB m g j:ℂ) • f (addAt (rowQ m g j) i s)

set_option maxHeartbeats 800000 in
theorem slab_deriv (s : Slab m.W R) (z : ℂ) :
    HasDerivAt (fun w => slab m g w s) (markSum m g (slab m g z) s) z := by
  induction s with
  | nil =>
    simp only [markSum,List.length_nil,Finset.range_zero,Finset.sum_empty,slab]
    exact hasDerivAt_const z _
  | cons a s ih =>
    obtain ⟨q,k⟩ := a
    have h := (ih.mul_const (reference m R ^ k)).mul (half_deriv m g q z)
    have he : markSum m g (slab m g z) ((q,k)::s) =
        markSum m g (slab m g z) s * reference m R ^ k * halfInsert m g q z +
        slab m g z s * reference m R ^ k *
          (∑ j, (rowB m g j:ℂ) • halfInsert m g (rowQ m g j + q) z) := by
      rw [markSum,List.length_cons,Finset.sum_range_succ']
      simp only [markSum,addAt,slab,Finset.sum_mul,Finset.mul_sum,smul_mul_assoc,
        mul_smul_comm]
    rw [he]
    exact h

def blank {W : ℕ} : ℕ → Slab W R
  | 0 => []
  | k+1 => (0,1)::(0,0)::blank k

theorem blank_step (k : ℕ) (z : ℂ) :
    slab m g z (blank k) =
      discStep m (enlarge g (by norm_num : (0:ℝ) ≤ 2)) z ^ k := by
  have hv : vertexFn (0 : Row m.W R) = 1 := by
    apply BoundedContinuousFunction.ext
    intro x
    change vertex 0 x = 1
    simp [vertex]
  induction k with
  | zero => rw [pow_zero]; rfl
  | succ k ih =>
    rw [blank,slab,slab,ih,pow_zero,mul_one,pow_one,pow_succ]
    simp only [halfInsert,hv,mul_one,reference,discStep,family,sandwich,X,
      freeRow,transferStep,mul_smul_comm,smul_mul_assoc,mul_assoc]

end Toda.Cylinder.Sine
