module

public import TodaHeat.GaussVerticalBase
public import TodaHeat.Resolvent

/-! Assemble the scalar estimates on the physical zero-sum plane. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open MeasureTheory Complex
open Toda.CyclicLimit (Particle)
open Toda.FreeMode (assemble)

theorem free_vertical (h : ℕ) [NeZero h] (m : ℝ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ c : ℝ, 1 ≤ c → ∀ y : ℝ, ∀ S : Op h,
      Resolves (vacuum h m) (-((c:ℂ)+2*Real.pi*I*y)) S → ‖S‖ ≤ C/(c+|y|) := by
  let B (b : Particle h) := ‖emit b‖ * 2 * ‖readMode b‖
  have p (b : Particle h) : 0 ≤ B b := by unfold B; positivity
  refine ⟨∑ b, B b,Finset.sum_nonneg (fun b _ => p b),?_⟩
  intro c hc y S s
  have cp : 0 < c := zero_lt_one.trans_le hc
  have bp : 0 ≤ ∑ b, B b := Finset.sum_nonneg (fun b _ => p b)
  have r (b : Particle h) := vertical_rate m b.val hc y
  choose W u d using fun b : Particle h => Kernel11.solve (r b).1
  apply S.opNorm_le_bound (by positivity)
  intro f
  have e : S f = ∑ b, emit b (W b (readMode b f)) := by
    apply (s _ _).mp
    have t : (∑ b, emit b (W b (readMode b f))).val = assemble W f.val := by
      funext i
      rw [Submodule.coe_sum,Finset.sum_apply]
      rfl
    rw [t]
    exact FreeMode.solve d f.property
  rw [e,Finset.sum_div,Finset.sum_mul]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun b _ => ?_)
  have a : ‖W b (readMode b f)‖ ≤ 2/(c+|y|) * ‖readMode b f‖ :=
    (Schur.estimate (kernel_mass (r b).1) _ _ (u b (readMode b f))).trans
      (mul_le_mul_of_nonneg_right (r b).2 (norm_nonneg _))
  refine ((emit b).le_opNorm _).trans ?_
  calc
    _ ≤ ‖emit b‖ * (2/(c+|y|) * (‖readMode b‖*‖f‖)) :=
      mul_le_mul_of_nonneg_left (a.trans
        (mul_le_mul_of_nonneg_left ((readMode b).le_opNorm f) (by positivity))) (norm_nonneg (emit b))
    _ = B b / (c+|y|) * ‖f‖ := by unfold B; ring

end Toda.Heat
