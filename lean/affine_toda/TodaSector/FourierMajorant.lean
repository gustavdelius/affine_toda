module

public import TodaGeneration.SmoothBound

/-! Interpolate the two available resolvent bounds to obtain an
integrable majorant for the squared resolvent on a vertical line. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter MeasureTheory

theorem line_integrable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    {f : ℝ → E} {v d K : ℝ} (hd : 0 < d) (c : Continuous f)
    (b : ∀ (y r : ℝ), 0 < r → (r ≤ d ∨ r ≤ |y| - v) → ‖f y‖ ≤ K * (r⁻¹)^2) :
    Integrable f := by
  let M := (1+|v|+d) / d
  have p : 0 < M := by unfold M; positivity
  refine ((Generation.bound_int M).const_mul K).mono' c.aestronglyMeasurable ?_
  refine Eventually.of_forall fun y => ?_
  unfold Generation.frequencyBound
  let r := (1+|y|)/M
  have e : r⁻¹ = M/(1+|y|) := inv_div _ _
  rw [← e]
  refine b y r (by unfold r; positivity) ?_
  have q : 1 + |v| + d = d * M := by
    unfold M
    rw [mul_div_cancel₀ _ hd.ne']
  by_cases h : |y| ≤ |v| + d
  · exact Or.inl ((div_le_iff₀ p).mpr (by linarith))
  · right
    have s : 0 ≤ |y| - |v| - d := by linarith
    have k : 1 ≤ M := (one_le_div hd).mpr (by linarith [abs_nonneg v])
    refine le_trans ?_ (sub_le_sub_left (le_abs_self v) |y|)
    apply (div_le_iff₀ p).mpr
    linarith [mul_le_mul_of_nonneg_left k s]

end Toda.Sector
