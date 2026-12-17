module

public import TodaProduct.SumRoot

/-! Uniform bounds on arbitrary partial sums give absolute summability.
Use the positive and negative half-lines separately in both coordinates. -/
@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Complex Set
open scoped _root_.Classical

theorem real_partial {ι : Type} {g : ι → ℝ} {M : ℝ}
    (b : ∀ s : Finset ι, |∑ i ∈ s, g i| ≤ M) (s : Finset ι) :
    ∑ i ∈ s, |g i| ≤ M + M := by
  rw [← Finset.sum_filter_add_sum_filter_not s (fun i => 0 ≤ g i)]
  apply add_le_add
  · calc
      _ = ∑ i ∈ s with 0 ≤ g i, g i :=
        Finset.sum_congr rfl fun _ h => abs_of_nonneg (Finset.mem_filter.mp h).2
      _ ≤ M := (abs_le.mp (b _)).2
  · calc
      _ = ∑ i ∈ s with ¬ 0 ≤ g i, -g i :=
        Finset.sum_congr rfl fun _ h => abs_of_neg (not_le.mp (Finset.mem_filter.mp h).2)
      _ ≤ M := by
        rw [Finset.sum_neg_distrib]
        exact neg_le.mp (abs_le.mp (b _)).1

theorem complex_partial {ι : Type} {g : ι → ℂ} {M : ℝ}
    (b : ∀ s : Finset ι, ‖∑ i ∈ s, g i‖ ≤ M) :
    Summable (fun i => ‖g i‖) := by
  have r (s : Finset ι) : |∑ i ∈ s, (g i).re| ≤ M := by
    rw [← re_sum]
    exact (abs_re_le_norm _).trans (b _)
  have t (s : Finset ι) : |∑ i ∈ s, (g i).im| ≤ M := by
    rw [← im_sum]
    exact (abs_im_le_norm _).trans (b _)
  refine summable_of_sum_le (fun _ => norm_nonneg _) (c := M + M + (M + M)) fun s => ?_
  refine (Finset.sum_le_sum (s := s) (fun i _ => norm_le_abs_re_add_abs_im (g i))).trans ?_
  rw [Finset.sum_add_distrib]
  exact add_le_add (real_partial r _) (real_partial t _)

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {K : E →L[ℂ] E}

theorem eigen_sum (h : Summable K.singularValue) :
    Summable (fun μ : ℂ => (mult K μ : ℝ) * ‖μ‖) := by
  let f := fun μ : ℂ => (mult K μ : ℝ) * ‖μ‖
  have s : Summable (f ∘ (↑) : {μ : ℂ // μ ≠ 0} → ℝ) := by
    simpa only [f,Function.comp_def,norm_mul,norm_natCast] using
      complex_partial (g := fun μ : {μ : ℂ // μ ≠ 0} => (mult K μ.val : ℂ) * μ.val)
        (partial_eigen_bound h)
  refine (summable_subtype_iff_indicator (s := {μ : ℂ | μ ≠ 0}) (f := f) |>.mp s).congr ?_
  intro μ
  by_cases q : μ = 0
  · simp [q,f]
  · exact indicator_of_mem q _

end Toda.ProdDet
