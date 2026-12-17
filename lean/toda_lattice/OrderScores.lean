import AverageIntegral

open Real Finset Equiv MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN
variable {I : Type} [LinearOrder I] [Fintype I] {m : ℕ}
    {X : Type} {b : X → ℝ≥0∞} {k : X → X → ℝ≥0∞} {γ : ℝ}

theorem ordered_product (hg : 0 ≤ γ) (x : I → X) (p : Perm I) (u : I → ℝ)
    (h : ∀ i, ENNReal.ofReal (exp (u i)) ≤ orderedLink b k x p i) :
    ENNReal.ofReal (exp (γ * ∑ i, u i)) ≤ ∏ i, orderedLink b k x p i ^ γ := by
  rw [mul_sum,exp_sum, ENNReal.ofReal_prod_of_nonneg (fun _ _ => (exp_pos _).le)]
  apply prod_le_prod
  intro i _
  refine le_trans ?_ (ENNReal.rpow_le_rpow (h i) hg)
  rw [ENNReal.ofReal_rpow_of_nonneg (exp_pos _).le hg,rpow_def_of_pos (exp_pos _),log_exp,
    mul_comm γ]

theorem average_mul {A : Type} [Fintype A] (f : A → ℝ) (c : ℝ) :
    average (fun p => c * f p) = c * average f := by
  rw [average,← mul_sum,average,mul_div_assoc]

/-- u is a log squared-distance gain. A positive gain requires m other labels
with at least that gain. No measurable selection of neighbours is needed. -/
theorem neighbour_scores (x : I → X) (u : I → ℝ) (hu : ∀ i, 0 ≤ u i)
    (hb : ∀ i, 1 ≤ b (x i))
    (hs : ∀ i, 0 < u i → ∃ s : Finset I, i ∈ s ∧ m < s.card ∧
      ∀ j ∈ s, j ≠ i → ENNReal.ofReal (exp (u i)) ≤ k (x i) (x j)) :
    ∃ f : Perm I → I → ℝ, (∀ p i, ENNReal.ofReal (exp (f p i)) ≤ orderedLink b k x p i) ∧
      (m:ℝ)/(m+1) * ∑ i, u i ≤ average (fun p => ∑ i, f p i) := by
  have per (i : I) : ∃ g : Perm I → ℝ,
      (∀ p, ENNReal.ofReal (exp (g p)) ≤ orderedLink b k x p i) ∧
      (m:ℝ)/(m+1) * u i ≤ average g := by
    have hn (p : Perm I) : 1 ≤ orderedLink b k x p i := (hb i).trans le_sup_left
    rcases (hu i).eq_or_lt with h|h
    · exact ⟨fun _ => 0, fun p => by simpa using hn p,by rw [← h,mul_zero,average_const]⟩
    obtain ⟨s,hi,hm,he⟩ := hs i h
    let g := fun p : Perm I => if ∀ j ∈ s, p i ≤ p j then 0 else u i
    refine ⟨g,?_,predecessor_gain hi hm h.le g ?_ ?_⟩
    · intro p
      unfold g
      split
      · simpa using hn p
      rename_i hh
      push Not at hh
      obtain ⟨j,hj,hji⟩ := hh
      refine (he j hj (by rintro rfl; exact (lt_irrefl _ hji))).trans (le_sup_of_le_right ?_)
      exact le_sup (f := fun j => k (x i) (x j)) (mem_filter.mpr ⟨mem_univ j,hji⟩)
    · intro p; unfold g; split <;> simp [hu]
    · intro p j hj hji
      rw [show g p = u i from ite_eq_right (fun hc => not_le.mpr hji (hc j hj))]
  choose g hg hh using per
  refine ⟨fun p i => g i p, fun p i => hg i p, ?_⟩
  rw [mul_sum, average_sum univ (fun p i => g i p)]
  exact sum_le_sum fun i _ => hh i

end Toda.NN
