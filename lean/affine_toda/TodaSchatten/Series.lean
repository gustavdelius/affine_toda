module

public import TodaHeat.PhaseClass
public import Mathlib.Analysis.Normed.Group.Tannery

/-! A summable rank-one expansion fixes the value of every admissible
partial trace. No uniform bound on the trace functionals is assumed. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Topology InnerProductSpace
open scoped InnerProductSpace ENNReal NNReal

variable {E ι : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {A : E →L[ℂ] E} {x : ι → E} {v : ι → E →L[ℂ] ℂ}

theorem series_limit (hs : HasSum (fun i => (v i).smulRight (x i)) A)
    (h : Summable fun i => ‖v i‖ * ‖x i‖) (P : Heat.PartialTrace E) :
    Tendsto (fun n => P.tr n A) atTop (𝓝 (∑' i, v i (x i))) := by
  obtain ⟨C,c,b⟩ := P.bound
  have q (n : ℕ) : P.tr n A = ∑' i, v i (P.p n (x i)) := by
    have d := hs.map (P.tr n) (P.tr n).continuous
    change HasSum (fun i => P.tr n ((v i).smulRight (x i))) (P.tr n A) at d
    simp_rw [P.rank] at d
    exact d.tsum_eq.symm
  simp_rw [q]
  refine tendsto_tsum_of_dominated_convergence (f := fun n i => v i (P.p n (x i)))
    (h.mul_left C) (fun i => (v i).continuous.continuousAt.tendsto.comp (P.strong (x i))) ?_
  refine Eventually.of_forall fun n i => ?_
  rw [mul_left_comm C]
  exact ((v i).le_opNorm _).trans (mul_le_mul_of_nonneg_left
    (((P.p n).le_opNorm _).trans (mul_le_mul_of_nonneg_right (b n) (norm_nonneg _)))
    (norm_nonneg _))

end Toda.Schatten
