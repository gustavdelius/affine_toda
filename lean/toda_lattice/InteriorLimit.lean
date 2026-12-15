import EndSource
import VacuumValue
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

def differenceLimit (L : ℝ) (x : Fin l → Point 1) (q : Fin l → Field R) :=
  (∑ j, ∑ k, (∑' n, continuumImage L |clockTime (x j)-clockTime (x k)|
    (x j).2 (x k).2 n) * ⟪q j,q k⟫) / 2

omit [DecidableEq R] in
theorem difference_limit {x : Fin l → Point 1} (q : Fin l → Field R)
    (hx : ∀ j, interiorPoint L (x j)) (hi : ∀ j, clockTime (x j) < 1/2) :
    Tendsto (fun i => imageLog (b.points x i) q) atTop (𝓝 (differenceLimit L x q)) :=
  b.imageLog_limit (b.points x) q (fun j k => |clockTime (x j)-clockTime (x k)|)
    (fun j => (x j).2)
    (fun j k => b.gap_limit (hx j) (hx k) (by linarith [hi j]) (by linarith [hi k]))
    (fun j => b.space_limit _ (hx j))
    (fun j k => b.gap_small (hx j) (hx k) (hi j) (hi k))

def fullRatio (t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1)
    (q : Fin l → Field R) (i : ℕ) :=
  b.vacuumValue (sample b.t t) u v i *
    exp (b.sourceValue t u v x q i + imageLog (b.points x i) q)

def ratioLimit (L t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1)
    (q : Fin l → Field R) :=
  freeElement L t u v * exp (sourceLimit L t u v x q + differenceLimit L x q)

theorem ratio_limit (ht : 0 < t) (hu : t < 1/2) (u v : Field (Index W R))
    {x : Fin l → Point 1} (q : Fin l → Field R) (hx : ∀ j, interiorPoint L (x j))
    (hi : ∀ j, clockTime (x j) < t) :
    Tendsto (b.fullRatio t u v x q) atTop (𝓝 (ratioLimit L t u v x q)) :=
  (b.vacuumValue_limit (sample_time b.grow ht) u v).mul
    (((b.source_limit ht hu u v q hx hi).add
      (b.difference_limit q hx (fun j => (hi j).trans hu))).rexp)

theorem ratio_eq (t : ℝ) (u v : Field (Index W R)) (x : Fin l → Point 1)
    (q : Fin l → Field R) (i : ℕ) (h : W ≤ b.w i)
    (hin : ∀ j, 0 < (b.atSite (x j) i).1.val ∧ (b.atSite (x j) i).1.val < sample b.t t i) :
    b.fullRatio t u v x q i =
      slabRatio ((b.rows R).m i) (fill (widen h R) u) (fill (widen h R) v)
        (sample b.t t i) (b.points x i) q := by
  unfold slabRatio
  rw [fullRatio,b.vacuumValue_eq _ _ _ i h,b.source_eq _ _ _ _ _ i h,
    Finset.prod_eq_one (fun j _ => by
      change copies (sample b.t t i) (b.atSite (x j) i).1.val / 2 = 1
      rw [copies_in (hin j).2 (hin j).1,div_self two_ne_zero]),one_mul]
  rfl

end Schedule
end Toda.Cylinder.Sine
