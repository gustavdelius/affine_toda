import SlabExpansion
import RowCount
import SlabCoefficient
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]
open Finset Toda.NN Toda.OS Toda.Transfer
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J : Type} [Fintype J] {l k : ℕ}
  (m : Mesh 1 L) (g : GasData J R 0)

abbrev Particle (m : Mesh 1 L) (J : Type) := Site m.T m.W × J

def rowIndex (a : Particle m J) : Site 0 m.W × J := ((0,a.1.2),a.2)

omit [Fintype R] [DecidableEq R] in
theorem sum_choices (s : Slab m.W R) (hs : RowCount s k m.T)
    (f : ℕ → Site 0 m.W × J → ℝ) :
    (∑ i ∈ range s.length, ∑ z, f (timeAt s i) z) =
    ∑ a : Particle m J, copies k a.1.1.val * f a.1.1.val (rowIndex m a) := by
  rw [hs (fun h => ∑ z, f h z)]
  simp [Particle,rowIndex,Fintype.sum_prod_type,mul_sum,Time]

def markOf (a : Particle m J) : Mark m.W R :=
  (a.1.1.val,shift (rowQ m g (rowIndex m a)))

def choiceWeight (k : ℕ) (a : Particle m J) :=
  copies k a.1.1.val * rowB m g (rowIndex m a)

def contribution (s : Slab m.W R) (u v : Field (Index m.W R)) (k : ℕ)
    (a : Fin l → Particle m J) :=
  (∏ j, choiceWeight m g k (a j)) *
    (‖reference m R‖ ^ duration s * exp (expansion s u v (markOf m g ∘ a)))

def prepend {A : Type} (a : A) (b : Fin l → A) : Fin (l+1) → A :=
  Fin.cons (α := fun _ => A) a b

def firstTerm (s : Slab m.W R) (u v : Field (Index m.W R)) (k l h : ℕ)
    (z : Site 0 m.W × J) :=
  rowB m g z * ∑ a : Fin l → Particle m J,
    (∏ j, choiceWeight m g k (a j)) *
      (‖reference m R‖ ^ duration s * exp
        (expansion s u v (prepend (h,shift (rowQ m g z)) (markOf m g ∘ a))))

theorem first_sum (s : Slab m.W R) (u v : Field (Index m.W R)) (k l : ℕ) :
    ∑ a : Fin (l+1) → Particle m J, contribution m g s u v k a =
    ∑ p : Particle m J, copies k p.1.1.val *
      firstTerm m g s u v k l p.1.1.val (rowIndex m p) := by
  rw [← (Fin.consEquiv (fun _ : Fin (l+1) => Particle m J)).sum_comp,Fintype.sum_prod_type]
  apply sum_congr rfl
  intro p _
  rw [firstTerm,mul_sum,mul_sum]
  apply sum_congr rfl
  intro a _
  rw [Fin.consEquiv_apply,contribution,Fin.prod_univ_succ]
  have he : markOf m g ∘ prepend p a = prepend (markOf m g p) (markOf m g ∘ a) := by
    funext j
    cases j using Fin.cases <;> simp [prepend]
  unfold prepend at he
  rw [he]
  simp only [Fin.cons_zero,Fin.cons_succ,choiceWeight,markOf,prepend,mul_assoc]

theorem ordered_sum (s : Slab m.W R) (u v : Field (Index m.W R)) (hs : RowCount s k m.T)
    (l : ℕ) : ordered m g u v l s =
      ∑ a : Fin l → Particle m J, contribution m g s u v k a := by
  induction l generalizing s with
  | zero => simp [ordered,contribution,expansion]
  | succ l ih =>
    rw [ordered,first_sum,← sum_choices m s hs (firstTerm m g s u v k l)]
    refine sum_congr rfl fun i hi => sum_congr rfl fun z _ => ?_
    rw [ih _ (count_add hs _ _),firstTerm]
    apply congrArg (fun x : ℝ => rowB m g z * x)
    apply sum_congr rfl
    intro a _
    rw [contribution,duration_add,expansion_step s u v (rowQ m g z) i (mem_range.mp hi)
      (prepend (timeAt s i,shift (rowQ m g z)) (markOf m g ∘ a)) (by simp [prepend])]
    simp only [prepend,Fin.cons_succ]

end Toda.Cylinder.Sine
