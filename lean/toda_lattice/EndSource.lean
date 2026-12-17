import SiteGaps
import EndLimit
import BlankLog
open Real Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L t : ℝ} {l : ℕ}
open scoped RealInnerProductSpace
variable {R : Type} [Fintype R] [DecidableEq R] {W : ℕ}
namespace Schedule
variable (b : Schedule L)

def points (x : Fin l → Point 1) (i : ℕ) := fun j => b.atSite (x j) i

def sourceValue (t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1)
    (q : Fin l → Field R) (i : ℕ) :=
  (∑ j, b.endValue (fun n => sample b.t t n - (b.atSite (x j) n).1.val) u
    (fun n => (b.atSite (x j) n).2) (q j) i) -
    ∑ j, b.endValue (fun n => (b.atSite (x j) n).1.val) v
      (fun n => (b.atSite (x j) n).2) (q j) i

theorem source_eq (t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1)
    (q : Fin l → Field R) (i : ℕ) (h : W ≤ b.w i) :
    b.sourceValue t u v x q i =
      ends (fill (widen h R) u) (fill (widen h R) v) (sample b.t t i) (b.points x i) q := by
  rw [sourceValue,← Finset.sum_sub_distrib,ends]
  apply Finset.sum_congr rfl
  intro j _
  rw [b.endValue_eq _ _ _ _ i h,b.endValue_eq _ _ _ _ i h,endTerm,
    propagate_symm (b.points x i j).1.val]
  rfl

def sourceLimit (L t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1)
    (q : Fin l → Field R) :=
  (∑ j, endLimit L (t-clockTime (x j)) u (x j).2 (q j)) -
    ∑ j, endLimit L (clockTime (x j)) v (x j).2 (q j)

theorem source_limit (ht : 0 < t) (hu : t < 1/2) (u v : Field (Index W R))
    {x : Fin l → Point 1} (q : Fin l → Field R) (hx : ∀ j, interiorPoint L (x j))
    (hi : ∀ j, clockTime (x j) < t) :
    Tendsto (b.sourceValue t u v x q) atTop (𝓝 (sourceLimit L t u v x q)) := by
  unfold sourceValue sourceLimit
  apply Tendsto.sub
  · apply tendsto_finsetSum
    intro j _
    exact b.endValue_limit (b.remaining_limit ht hu (hx j) (hi j)) u _ _ (b.space_limit _ (hx j))
  · apply tendsto_finsetSum
    intro j _
    exact b.endValue_limit (b.clock_limit _ (hx j) (by linarith [hi j])) v _ _
      (b.space_limit _ (hx j))

end Schedule
end Toda.Cylinder.Sine
