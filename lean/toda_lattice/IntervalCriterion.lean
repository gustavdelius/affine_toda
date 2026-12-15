import RatioBound
import SlabCriterion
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

open Filter Topology MeasureTheory

theorem ticks_fit (hk : (k:ℝ) * m.a ≤ 1/2) : k ≤ m.T := by
  by_contra! h
  have he : (m.T:ℝ) + 1 ≤ k := by exact_mod_cast Nat.succ_le_of_lt h
  linarith [m.time,mul_le_mul_of_nonneg_right he m.pos.le]

namespace Schedule
variable (b : Schedule L)

def values (t : ℝ) (u v : Field (Index W R)) (l i : ℕ)
    (x : Mesh.Sites ((b.rows R).m i) l) :=
  if h : W ≤ b.w i then
    intervalDensity ((b.rows R).m i) g (fill (widen h R) u) (fill (widen h R) v)
      (sample b.t t i) x
  else 0

theorem interval_short {t : ℝ} (ht : 0 < t) (hu : t < 1/2) :
    ∀ᶠ i in atTop, (sample b.t t i:ℝ) * dt (b.t i) ≤ 1/2 :=
  ((sample_time b.grow ht).eventually (gt_mem_nhds hu)).mono fun _ h => le_of_lt h

theorem values_sum {t : ℝ} (ht : 0 < t) (hu : t < 1/2) (u v : Field (Index W R)) (l : ℕ) :
    ∀ᶠ i in atTop, b.gasOrder g t u v l i =
      (((b.rows R).m i).a^2)^l * ∑ x, b.values g t u v l i x := by
  filter_upwards [b.wide W,b.interval_short ht hu] with i hi hk
  simp only [gasOrder,values,dite_eq_left hi]
  exact interval_sum _ _ _ _ (ticks_fit ((b.rows R).m i) hk) _

theorem values_bound {t : ℝ} (ht : 0 < t) (hu : t < 1/2) (u v : Field (Index W R)) (l : ℕ) :
    ∀ᶠ i in atTop, ∀ x, ‖b.values g t u v l i x‖ ≤
      densityCap L g u v l * g.density (((b.rows R).m i).pairs Fin.elim0 x) := by
  filter_upwards [b.wide W,b.interval_short ht hu] with i hi hk x
  rw [values,dite_eq_left hi]
  exact density_bound _ _ b.length hi u v hk x

def IntervalLimits : Prop :=
  ∀ W, ∀ (u v : Field (Index W R)), ∀ l : ℕ, 0 < l → ∀ t : ℝ, 0 < t → t < 1/2 →
    ∃ F : (Fin l → Point 1) → ℝ, ∀ᵐ x ∂area 1 L l,
      Tendsto (fun i => b.values g t u v l i (((b.rows R).m i).locate ∘ x)) atTop (𝓝 (F x))

theorem densities_of_intervals (h : b.IntervalLimits g) : b.SlabDensities g := by
  have ht : Tendsto dt atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  filter_upwards [ht.eventually (gt_mem_nhds (by norm_num : (0:ℝ) < 1/2))] with n hn W u v l hl
  obtain ⟨F,hF⟩ := h W u v l hl (dt n) (dt_pos n) hn
  exact ⟨_,F,_,densityCap_nonneg g u v l,b.values_sum g (dt_pos n) hn u v l,
    b.values_bound g (dt_pos n) hn u v l,hF⟩

end Schedule

end Toda.Cylinder.Sine
