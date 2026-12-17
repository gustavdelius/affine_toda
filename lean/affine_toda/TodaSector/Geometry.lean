module

public import TodaSector.Frame
public import TodaSector.Maximal

/-! Uniform resolvent bounds on each admissible contour. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

variable (s : Sectorial A α v) (ha : a < α) (hc : v < c)
include s

omit [CompleteSpace E] in
theorem sector_left : Left A := by
  refine ⟨α,fun z h => (s.inverse z ?_).1⟩
  exact fun hz => (not_le.mpr h) hz.1

include ha hc

theorem frame_bound (hz : z ∈ frame a c) :
    -z ∈ A.resolventSet ∧ ‖R A z‖ ≤ (min (α-a) (c-v))⁻¹ := by
  have p := lt_min (sub_pos.mpr ha) (sub_pos.mpr hc)
  have q : min (α-a) (c-v) ≤ α-z.re ∨ min (α-a) (c-v) ≤ |z.im|-v := by
    rcases hz with h|h
    · rw [h.1]
      exact .inl (min_le_left _ _)
    · rw [h.2]
      exact .inr (min_le_right _ _)
  have n := numerical_strip s.numerical
  exact ⟨outside n (sector_left s) p q,bound n (sector_left s) p q⟩

theorem side_first :
    IntervalIntegrable (fun y : ℝ => first A t (a+y*I)) volume (-c) c :=
  (side_cont fun _ h => (first_deriv
    (region (numerical_strip s.numerical) (sector_left s) ha hc (.inl h)) t).differentiableAt).intervalIntegrable _ _

omit ha in
theorem ray_first (ht : 0 < t) (y : ℝ) (hy : c ≤ |y|) :
    IntegrableOn (fun x : ℝ => first A t (x+y*I)) (Ioi b) :=
  first_int (numerical_strip s.numerical) (sector_left s) hc ht y hy

end Toda.Sector
