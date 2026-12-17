import ShiftLimit
import SlabTimes
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

open Finset Toda.Cylinder.Mode
variable {V : ℕ}

theorem fill_dot {D E : Type} [Fintype D] [Fintype E] (e : D ↪ E)
    (u : Field D) (v : Field E) :
    ⟪fill e u,v⟫ = ∑ i, v (e i) * u i := by
  classical
  simp only [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,Pi.star_apply,star_trivial,fill]
  rw [← sum_subset (subset_univ (univ.map e)) (by
    intro j _ hj
    rw [pad_off e _ (by rintro ⟨i,rfl⟩; exact hj (mem_map.mpr ⟨i,mem_univ _,rfl⟩)),mul_zero])]
  simp only [sum_map,pad_on]

def endCap (u : Field (Index W R)) (q : Field R) := ∑ j, |q j.2| * |u j|

theorem end_bound (h : W ≤ V) (u : Field (Index W R)) (k : ℕ) (x : Fin (V+1))
    (q : Field R) :
    ‖⟪fill (widen h R) u, propagate k (pointShift x q)⟫‖ ≤ endCap u q := by
  rw [fill_dot,endCap]
  refine (norm_sum_le _ _).trans (sum_le_sum fun j _ => ?_)
  rw [norm_mul,Real.norm_eq_abs,Real.norm_eq_abs]
  apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
  let i := widen h R j
  change |decay i.1 ^ k * pointShift x q i| ≤ |q i.2|
  rw [abs_mul,abs_of_pos (pow_pos (decay_pos i.1) _)]
  refine (mul_le_of_le_one_left (abs_nonneg _) (pow_le_one₀ (decay_pos _).le
    (decay_lt _).le)).trans ((point_bound x q i).trans ?_)
  exact div_le_self (abs_nonneg _) (one_le_sqrt.mpr (by simp [coord]))

omit [DecidableEq R] in
theorem free_dot_bound (h : W ≤ V) (u v : Field (Index W R)) (k : ℕ) :
    ⟪fill (widen h R) u,propagate k (fill (widen h R) v)⟫ ≤ ∑ j, |v j| * |u j| := by
  rw [fill_dot]
  refine sum_le_sum fun j _ => ?_
  let i := widen h R j
  change decay i.1 ^ k * pad (widen h R) v.ofLp (widen h R j) * u j ≤ _
  rw [pad_on]
  refine (le_abs_self _).trans ?_
  rw [abs_mul,abs_mul,abs_of_pos (pow_pos (decay_pos i.1) _)]
  exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_left (abs_nonneg _)
    (pow_le_one₀ (decay_pos _).le (decay_lt _).le)) (abs_nonneg _)

end Toda.Cylinder.Sine
