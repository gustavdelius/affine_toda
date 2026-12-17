module

public import TodaProof.Operator
public import Mathlib.Analysis.ODE.Gronwall
public import Mathlib.Analysis.Calculus.Deriv.Prod

/-! Propagation from a vanishing left tail by Grönwall's inequality
for the vector of values and first derivatives. -/
@[expose] public section
noncomputable section
namespace Toda.Control
open Toda.Domain Toda.Spectrum Filter Topology Set

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}
  {f : FieldVec ι} {b : ℝ}

private def state (f : FieldVec ι) (x : ℝ) := fun i => (f i x, deriv (f i) x)
private def changeRate (f : FieldVec ι) (x : ℝ) :=
  fun i => (deriv (f i) x, deriv (deriv (f i)) x)

private theorem estimate (pot : Potential V) (h : op V z f = 0) :
    ∃ K : ℝ, ∀ x, ‖changeRate f x‖ ≤ K * ‖state f x‖ := by
  choose C hc using fun i j => bounded (pot.cont i j) (pot.left i j).choose_spec
    (pot.right i j).choose_spec
  let B := fun i => ∑ j, |C i j|
  let K := max 1 ((∑ i, B i) + ‖z‖)
  have one : 1 ≤ K := le_max_left _ _
  refine ⟨K, fun x => ?_⟩
  have small (j : ι) : ‖f j x‖ ≤ ‖state f x‖ :=
    (norm_fst_le (state f x j)).trans (norm_le_pi_norm (state f x) j)
  refine (pi_norm_le_iff_of_nonneg (mul_nonneg (zero_le_one.trans one) (norm_nonneg _))).mpr ?_
  intro i
  apply norm_prod_le_iff.mpr
  constructor
  · exact ((norm_snd_le (state f x i)).trans (norm_le_pi_norm (state f x) i)).trans
      (le_mul_of_one_le_left (norm_nonneg _) one)
  · have eq : deriv (deriv (f i)) x = (∑ j, V x i j * f j x) - z * f i x :=
      (sub_eq_zero.mp (congrFun (congrFun h i) x)).symm
    change ‖deriv (deriv (f i)) x‖ ≤ _
    rw [eq]
    have b : B i ≤ ∑ j, B j := Finset.single_le_sum
      (f := B) (fun j _ => Finset.sum_nonneg fun k _ => abs_nonneg (C j k)) (Finset.mem_univ i)
    calc
      _ ≤ ‖∑ j, V x i j * f j x‖ + ‖z * f i x‖ := norm_sub_le _ _
      _ ≤ B i * ‖state f x‖ + ‖z‖ * ‖state f x‖ := by
        apply add_le_add
        · unfold B
          rw [Finset.sum_mul]
          apply (norm_sum_le _ _).trans
          refine Finset.sum_le_sum fun j _ => ?_
          rw [norm_mul]
          exact mul_le_mul ((hc i j x).trans (le_abs_self _)) (small j)
            (norm_nonneg _) (abs_nonneg _)
        · rw [norm_mul]
          exact mul_le_mul_of_nonneg_left (small i) (norm_nonneg _)
      _ ≤ K * ‖state f x‖ := by
        rw [← add_mul]
        exact mul_le_mul_of_nonneg_right ((add_le_add b le_rfl).trans (le_max_right _ _))
          (norm_nonneg _)

theorem unique (pot : Potential V) (hf : f ∈ twice ι) (h : op V z f = 0)
    (e : ∀ x ≤ b, ∀ i, f i x = 0) : f = 0 := by
  let a := b - 1
  have ab : a < b := sub_lt_self _ zero_lt_one
  have init : state f a = 0 := by
    funext i
    have eq : f i =ᶠ[𝓝 a] (fun _ => 0) := by
      filter_upwards [gt_mem_nhds ab] with x hx
      exact e x (le_of_lt hx) i
    change (f i a, deriv (f i) a) = (0,0)
    rw [e a ab.le i, eq.deriv_eq, deriv_const]
  have d (x : ℝ) : HasDerivAt (state f) (changeRate f x) x :=
    hasDerivAt_pi.mpr fun i => ((hf i).1 x).hasDerivAt.prodMk ((hf i).2.1 x).hasDerivAt
  have c : Continuous (state f) := continuous_iff_continuousAt.mpr fun x => (d x).continuousAt
  obtain ⟨K, bound⟩ := estimate pot h
  funext i x
  rcases le_total x b with hx | hx
  · exact e x hx i
  have v : state f x = 0 := eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right
    (b := x) c.continuousOn (fun y _ => (d y).hasDerivWithinAt) init
    (fun y _ => bound y) x ⟨ab.le.trans hx, le_rfl⟩
  exact congrArg Prod.fst (congrFun v i)

end Toda.Control
