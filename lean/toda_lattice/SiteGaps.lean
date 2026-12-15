import Mathlib.Data.Nat.Dist
import TimeSamples
import IntervalSites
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

theorem real_gap (n m : ℕ) (a : ℝ) (ha : 0 < a) :
    (Nat.dist n m:ℝ) * a = |(n:ℝ)*a - (m:ℝ)*a| := by
  rcases le_total n m with h|h
  · rw [Nat.dist_eq_sub_of_le h,Nat.cast_sub h,sub_mul,abs_of_nonpos]
    · ring
    · exact sub_nonpos.mpr (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr h) ha.le)
  · rw [Nat.dist_eq_sub_of_le_right h,Nat.cast_sub h,sub_mul,abs_of_nonneg]
    exact sub_nonneg.mpr (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr h) ha.le)

theorem gap_limit {x y : Point 1} (hx : interiorPoint L x) (hy : interiorPoint L y)
    (hx' : clockTime x < 1) (hy' : clockTime y < 1) :
    Tendsto (fun i => (Nat.dist (b.atSite x i).1.val (b.atSite y i).1.val:ℝ) * dt (b.t i))
      atTop (𝓝 |clockTime x - clockTime y|) :=
  ((b.clock_limit x hx hx').sub (b.clock_limit y hy hy')).abs.congr'
    (Eventually.of_forall fun i => (real_gap _ _ _ (dt_pos (b.t i))).symm)

theorem gap_small {x y : Point 1} (hx : interiorPoint L x) (hy : interiorPoint L y)
    (hx' : clockTime x < 1/2) (hy' : clockTime y < 1/2) :
    ∀ᶠ i in atTop, (Nat.dist (b.atSite x i).1.val (b.atSite y i).1.val:ℝ) * dt (b.t i) ≤ 1/2 := by
  have he : |clockTime x - clockTime y| < 1/2 := by
    rw [abs_lt]
    constructor <;> linarith [clock_pos x,clock_pos y]
  exact ((b.gap_limit hx hy (by linarith) (by linarith)).eventually
    (gt_mem_nhds he)).mono fun _ h => le_of_lt h

theorem inside {x : Point 1} (ht : 0 < t) (hu : t < 1/2)
    (hx : interiorPoint L x) (hx' : clockTime x < t) :
    ∀ᶠ i in atTop, 0 < (b.atSite x i).1.val ∧ (b.atSite x i).1.val < sample b.t t i := by
  have he := b.clock_limit x hx (by linarith)
  filter_upwards [he.eventually (lt_mem_nhds (clock_pos x)),
    Tendsto.eventually_lt he (sample_time b.grow ht) hx'] with i hi hi'
  have h : 0 < ((b.atSite x i).1.val:ℝ) := pos_of_mul_pos_left hi (dt_pos _).le
  exact ⟨Nat.cast_pos.mp h,Nat.cast_lt.mp (lt_of_mul_lt_mul_right hi' (dt_pos _).le)⟩

theorem outside {x : Point 1} (ht : 0 < t) (hx : interiorPoint L x)
    (hx' : clockTime x < 1) (hs : t < clockTime x) :
    ∀ᶠ i in atTop, sample b.t t i < (b.atSite x i).1.val := by
  filter_upwards [Tendsto.eventually_lt (sample_time b.grow ht)
    (b.clock_limit x hx hx') hs] with i hi
  exact Nat.cast_lt.mp (lt_of_mul_lt_mul_right hi (dt_pos _).le)

theorem remaining_limit {x : Point 1} (ht : 0 < t) (hu : t < 1/2)
    (hx : interiorPoint L x) (hx' : clockTime x < t) :
    Tendsto (fun i => (↑(sample b.t t i - (b.atSite x i).1.val):ℝ) * dt (b.t i)) atTop
      (𝓝 (t - clockTime x)) := by
  refine ((sample_time b.grow ht).sub (b.clock_limit x hx (by linarith))).congr' ?_
  filter_upwards [b.inside ht hu hx hx'] with i hi
  rw [Nat.cast_sub hi.2.le,sub_mul]

end Schedule
end Toda.Cylinder.Sine
