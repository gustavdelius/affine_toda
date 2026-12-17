module

public import TodaResolvent.PaisKernel
public import Mathlib.Data.Finset.Max

/-! Discrete Volterra stability without a small norm assumption. The
ordered set of earlier nodes handles ties with strict inequality. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Finset
variable {I : Type*} (x : I → ℝ)

theorem ordered_sum (s : Finset I) (w : I → ℝ) (hw : ∀ i, 0 ≤ w i) :
    1 + ∑ i ∈ s, w i * Real.exp (∑ j ∈ s with x j < x i, w j) ≤
      Real.exp (∑ j ∈ s, w j) := by
  classical
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    rcases s.eq_empty_or_nonempty with rfl|hne
    · simp
    obtain ⟨i,hi,hmax⟩ := s.exists_max_image x hne
    have cut (k) (hk : k ∈ s) : s.filter (fun j => x j < x k) =
        (s.erase i).filter (fun j => x j < x k) := by
      ext j
      by_cases hj : j = i
      · subst j
        simp [not_lt_of_ge (hmax k hk)]
      · simp [hj]
    have step := ih _ (erase_ssubset hi)
    rw [← add_sum_erase _ _ hi, ← add_sum_erase s w hi, Real.exp_add]
    let W := ∑ j ∈ s.erase i, w j
    have l : (∑ j ∈ s with x j < x i, w j) ≤ W := by
      rw [cut i hi]
      exact sum_le_sum_of_subset_of_nonneg (filter_subset _ _) (fun j _ _ => hw j)
    have t : (∑ k ∈ s.erase i, w k * Real.exp (∑ j ∈ s with x j < x k, w j)) =
        ∑ k ∈ s.erase i, w k * Real.exp (∑ j ∈ s.erase i with x j < x k, w j) :=
      sum_congr rfl fun k hk => by rw [cut k (mem_of_mem_erase hk)]
    rw [t]
    have b := mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr l) (hw i)
    have c := mul_le_mul_of_nonneg_right (Real.add_one_le_exp (w i)) (Real.exp_pos W).le
    dsimp [W] at b c
    linarith

variable [Fintype I]

def earlier (i : I) := univ.filter fun j => x j < x i

theorem gronwall {p q e : I → ℝ} {ε : ℝ} (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i)
    (he : 0 ≤ ε) (ineq : ∀ i, e i ≤ p i * (ε + ∑ j ∈ earlier x i, q j * e j))
    (i : I) : e i ≤ p i * (ε * Real.exp (∑ j, p j * q j)) := by
  let w := fun i => p i * q i
  have hw j : 0 ≤ w j := mul_nonneg (hp j) (hq j)
  have bound (s : Finset I) (k : I) (hs : earlier x k = s) :
      e k ≤ p k * (ε * Real.exp (∑ j ∈ s, w j)) := by
    induction s using Finset.strongInductionOn generalizing k with
    | _ s ih =>
      have cut (i) (hi : i ∈ s) : earlier x i = s.filter (fun j => x j < x i) := by
        rw [← hs] at hi ⊢
        have hik := (mem_filter.mp hi).2
        ext j
        simp only [earlier, mem_filter, mem_univ, true_and]
        exact ⟨fun h => ⟨h.trans hik,h⟩,fun h => h.2⟩
      have r (i) (hi : i ∈ s) : q i * e i ≤
          (w i * Real.exp (∑ j ∈ s with x j < x i, w j)) * ε := by
        have lt : s.filter (fun j => x j < x i) ⊂ s :=
          ⟨filter_subset _ _, fun h => (lt_irrefl _ (mem_filter.mp (h hi)).2)⟩
        refine (mul_le_mul_of_nonneg_left (ih _ lt i (cut i hi)) (hq i)).trans_eq ?_
        unfold w
        ring
      refine (ineq k).trans (mul_le_mul_of_nonneg_left ?_ (hp k))
      rw [hs]
      have t := mul_le_mul_of_nonneg_right (ordered_sum x s w hw) he
      rw [add_mul, one_mul, sum_mul] at t
      exact (add_le_add_right (sum_le_sum r) ε).trans (t.trans_eq (mul_comm _ _))
  exact (bound _ i rfl).trans (mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
      (sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun j _ _ => hw j))) he) (hp i))

end Toda.Pais
