import IntervalSum
import EndpointBound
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

def ratioCap (L : ℝ) (u v : Field (Index W R)) (q : Fin l → Field R) :=
  exp (∑ j, |v j| * |u j|) * exp ((∑ i, (endCap u (q i) + endCap v (q i))) +
    (∑ i, ∑ j, (∑' n, capImage L n) * ‖⟪q i,q j⟫‖) / 2)

theorem ends_bound (h : W ≤ m.W) (u v : Field (Index W R))
    (k : ℕ) (x : Fin l → Site m.T m.W) (q : Fin l → Field R) :
    ends (fill (widen h R) u) (fill (widen h R) v) k x q ≤
      ∑ i, (endCap u (q i) + endCap v (q i)) := by
  apply sum_le_sum
  intro i _
  rw [endTerm,propagate_symm (x i).1.val]
  exact (le_abs_self _).trans ((abs_sub _ _).trans (add_le_add
    (end_bound h u _ _ _) (end_bound h v _ _ _)))

theorem vacuum_bound (h : W ≤ m.W) (u v : Field (Index W R)) (k : ℕ) :
    ‖vacuumTerm m (fill (widen h R) u) (fill (widen h R) v) k‖ ≤
      exp (∑ j, |v j| * |u j|) := by
  rw [vacuumTerm,Real.norm_of_nonneg (by positivity)]
  exact (mul_le_of_le_one_left (exp_pos _).le
    (pow_le_one₀ (norm_nonneg _) (base_bounds m R).2)).trans
      (exp_le_exp.mpr (free_dot_bound h u v k))

theorem ratio_bound (hL : 0 < L) (h : W ≤ m.W) (u v : Field (Index W R))
    (ht : (k:ℝ) * m.a ≤ 1/2) (x : Fin l → Site m.T m.W) (q : Fin l → Field R) :
    ‖slabRatio m (fill (widen h R) u) (fill (widen h R) v) k x q‖ ≤ ratioCap L u v q := by
  by_cases hx : ∀ i, (x i).1.val ≤ k
  · have hh (i j : Fin l) : (Nat.dist (x i).1.val (x j).1.val:ℝ) * m.a ≤ 1/2 := by
      have hd : Nat.dist (x i).1.val (x j).1.val ≤ k := by
        have := hx i
        have := hx j
        unfold Nat.dist
        omega
      exact (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hd) m.pos.le).trans ht
    rw [slabRatio,norm_mul,norm_mul,ratioCap,Real.norm_of_nonneg (exp_pos _).le]
    apply mul_le_mul _ _ (exp_pos _).le (exp_pos _).le
    · refine (mul_le_of_le_one_left (norm_nonneg _) ?_).trans (vacuum_bound m h u v k)
      rw [norm_prod]
      apply prod_le_one₀ (fun _ _ => norm_nonneg _)
      intro i _
      obtain ⟨ha,hb⟩ := copies_range k (x i).1.val
      rw [Real.norm_of_nonneg (by positivity)]
      linarith
    · exact exp_le_exp.mpr (add_le_add (ends_bound m h u v k x q)
        ((le_abs_self _).trans (imageLog_bound hL m x q hh)))
  · push Not at hx
    obtain ⟨i,hi⟩ := hx
    rw [slabRatio,prod_eq_zero (mem_univ i) (by rw [copies_out hi,zero_div]),
      zero_mul,zero_mul,norm_zero,ratioCap]
    positivity

def densityCap (L : ℝ) (g : GasData J R 0) (u v : Field (Index W R)) (l : ℕ) :=
  ∑ j : Fin l → J, ratioCap L u v (g.charge ∘ j)

omit [DecidableEq R] in
theorem densityCap_nonneg (u v : Field (Index W R)) (l : ℕ) :
    0 ≤ densityCap L g u v l := by
  unfold densityCap ratioCap
  exact sum_nonneg fun _ _ => by positivity

theorem density_bound (hL : 0 < L) (h : W ≤ m.W) (u v : Field (Index W R))
    (ht : (k:ℝ) * m.a ≤ 1/2) (x : Fin l → Site m.T m.W) :
    ‖intervalDensity m g (fill (widen h R) u) (fill (widen h R) v) k x‖ ≤
      densityCap L g u v l * g.density (m.pairs Fin.elim0 x) := by
  apply interval_domination
  intro j
  exact (ratio_bound m hL h u v ht x (g.charge ∘ j)).trans
    (single_le_sum (f := fun j : Fin l → J => ratioCap L u v (g.charge ∘ j))
      (fun _ _ => by unfold ratioCap; positivity) (mem_univ j))

end Toda.Cylinder.Sine
