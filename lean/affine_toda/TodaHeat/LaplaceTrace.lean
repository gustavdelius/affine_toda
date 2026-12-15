module

public import TodaHeat.LaplaceTraceBase

/-! A bounded continuous kernel gives a second rank-one integral over
the product measure. Both integrals have finite nuclear cost. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {α : Type*} [TopologicalSpace α] [MeasurableSpace α] [BorelSpace α]
  [SecondCountableTopology α] {μ : Measure α} [IsFiniteMeasure μ]
  {u : α → E} {v : α → E →L[ℂ] ℂ} {K : α → α → ℂ}

omit [MeasurableSpace α] [BorelSpace α] [SecondCountableTopology α] in
theorem RankFamily.product (r : RankFamily u v) (k : Minor.Good K) :
    RankFamily (fun z : α × α => u z.1) (fun z => K z.1 z.2 • v z.2) := by
  obtain ⟨D,p,d⟩ := k.bound
  obtain ⟨U,b⟩ := r.bu
  obtain ⟨V,c⟩ := r.bv
  refine ⟨r.cu.comp continuous_fst,k.cont.smul (r.cv.comp continuous_snd),
    ⟨U,fun z => b z.1⟩,D*V,fun z => ?_⟩
  rw [norm_smul]
  exact mul_le_mul (d _ _) (c z.2) (norm_nonneg _) p

variable [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E] {A : E →L[ℂ] E}

omit [CompleteSpace E] in
theorem nuclear_integrals (k : Minor.Good K) (r : RankFamily u v)
    (hA : ∀ f, A f = (∫ x, v x f • u x ∂μ) - ∫ x, ∫ y, (K x y * v y f) • u x ∂μ ∂μ) :
    Integrable (fun x => ‖v x‖ * ‖u x‖) μ ∧
    Integrable (fun z : α × α => ‖K z.1 z.2 • v z.2‖ * ‖u z.1‖) (μ.prod μ) ∧
    A = (∫ x, (v x).smulRight (u x) ∂μ) -
      ∫ z : α × α, (K z.1 z.2 • v z.2).smulRight (u z.1) ∂μ.prod μ := by
  have q := r.product k
  refine ⟨r.nuclear,q.nuclear,?_⟩
  apply ContinuousLinearMap.ext
  intro f
  have i : Integrable (fun z : α × α => (K z.1 z.2 * v z.2 f) • u z.1) (μ.prod μ) :=
    (ContinuousLinearMap.apply ℂ E f).integrable_comp q.integrable
  rw [hA,sub_apply,ContinuousLinearMap.integral_apply r.integrable,
    ContinuousLinearMap.integral_apply q.integrable]
  exact congrArg (fun b => (∫ x, v x f • u x ∂μ) - b) (integral_prod _ i).symm

theorem trace_limit (P : PartialTrace E) (k : Minor.Good K) (cu : Continuous u)
    (cv : Continuous v) (bu : ∃ B : ℝ, ∀ x, ‖u x‖ ≤ B) (bv : ∃ B : ℝ, ∀ x, ‖v x‖ ≤ B)
    (hA : ∀ f, A f = (∫ x, v x f • u x ∂μ) - ∫ x, ∫ y, (K x y * v y f) • u x ∂μ ∂μ) :
    Tendsto (fun n => P.tr n A) atTop
      (𝓝 ((∫ x, v x (u x) ∂μ) - ∫ x, ∫ y, K x y * v y (u x) ∂μ ∂μ)) := by
  have r : RankFamily u v := ⟨cu,cv,bu,bv⟩
  have q := r.product k
  have i : Integrable (fun z : α × α => K z.1 z.2 * v z.2 (u z.1)) (μ.prod μ) := q.diagonal
  rw [(nuclear_integrals k r hA).2.2,← integral_prod _ i]
  simp only [map_sub]
  exact (r.limit P).sub (q.limit P)

end Toda.Heat
