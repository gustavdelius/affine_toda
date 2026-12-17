module

public import TodaContinuum.MinorAction
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
public import Mathlib.MeasureTheory.Integral.DominatedConvergence
public import Mathlib.Analysis.Normed.Operator.BoundedLinearMaps

/-! A partial trace only needs its rank-one formula and a uniformly
bounded strong approximation of the identity. The approximants need
not be orthogonal in the chosen Banach space norm. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory

structure PartialTrace (E : Type*) [NormedAddCommGroup E] [NormedSpace ℂ E] where
  p : ℕ → E →L[ℂ] E
  tr : ℕ → (E →L[ℂ] E) →L[ℂ] ℂ
  bound : ∃ C : ℝ, 0 ≤ C ∧ ∀ n, ‖p n‖ ≤ C
  strong : ∀ x, Tendsto (fun n => p n x) atTop (𝓝 x)
  rank : ∀ n (x : E) (v : E →L[ℂ] ℂ), tr n (v.smulRight x) = v (p n x)

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {α : Type*} [TopologicalSpace α] [MeasurableSpace α] [BorelSpace α]
  [SecondCountableTopology α] {μ : Measure α} [IsFiniteMeasure μ]
  {u : α → E} {v : α → E →L[ℂ] ℂ}

structure RankFamily (u : α → E) (v : α → E →L[ℂ] ℂ) : Prop where
  cu : Continuous u
  cv : Continuous v
  bu : ∃ B : ℝ, ∀ x, ‖u x‖ ≤ B
  bv : ∃ B : ℝ, ∀ x, ‖v x‖ ≤ B

theorem RankFamily.integrable (r : RankFamily u v) :
    Integrable (fun x => (v x).smulRight (u x)) μ := by
  have c : Continuous (fun x => (v x).smulRight (u x)) :=
    ((ContinuousLinearMap.smulRightL ℂ E E).continuous.comp r.cv).clm_apply r.cu
  obtain ⟨U,b⟩ := r.bu
  obtain ⟨V,d⟩ := r.bv
  refine Integrable.of_bound c.aestronglyMeasurable (V*U) ?_
  filter_upwards with x
  rw [ContinuousLinearMap.norm_smulRight_apply]
  exact mul_le_mul (d x) (b x) (norm_nonneg _) ((norm_nonneg _).trans (d x))

theorem RankFamily.nuclear (r : RankFamily u v) :
    Integrable (fun x => ‖v x‖ * ‖u x‖) μ := by
  simpa only [ContinuousLinearMap.norm_smulRight_apply] using (r.integrable (μ := μ)).norm

theorem RankFamily.diagonal (r : RankFamily u v) :
    Integrable (fun x => v x (u x)) μ :=
  r.nuclear.mono' (r.cv.clm_apply r.cu).aestronglyMeasurable
    (Eventually.of_forall fun x => (v x).le_opNorm _)

variable [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

theorem RankFamily.limit (r : RankFamily u v) (P : PartialTrace E) :
    Tendsto (fun n => P.tr n (∫ x, (v x).smulRight (u x) ∂μ))
      atTop (𝓝 (∫ x, v x (u x) ∂μ)) := by
  obtain ⟨C,p,b⟩ := P.bound
  simp_rw [← ContinuousLinearMap.integral_comp_comm _ (r.integrable (μ := μ)),P.rank]
  refine tendsto_integral_of_dominated_convergence (fun x => C * (‖v x‖ * ‖u x‖))
    (fun n => (r.cv.clm_apply ((P.p n).continuous.comp r.cu)).aestronglyMeasurable)
    (r.nuclear.const_mul _) (fun n => ?_) ?_
  · filter_upwards with x
    refine ((v x).le_opNorm _).trans ?_
    rw [mul_left_comm C]
    exact mul_le_mul_of_nonneg_left (((P.p n).le_opNorm _).trans
      (mul_le_mul_of_nonneg_right (b n) (norm_nonneg _))) (norm_nonneg _)
  filter_upwards with x
  exact (v x).continuous.continuousAt.tendsto.comp (P.strong _)

end Toda.Heat
