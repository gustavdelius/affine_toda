module

public import TodaHeat.LaplaceTraceBase
public import TodaHeat.Formula

/-! Dominated convergence identifies the Laplace transform of the
limiting relative trace. The first step only needs scalar observations. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set
open Toda.Laplace (ν)

theorem hasTransform_of_observations {F : ℕ → ℝ → ℂ} {d : ℂ → ℂ} {H : ℝ → ℂ}
    (c : ContinuousOn H (Ioi 0))
    (tr : ∀ t, 0 < t → Tendsto (fun n => F n t) atTop (𝓝 (H t)))
    (data : ∀ᶠ s : ℝ in atTop,
      (∀ n, Integrable (fun t => (Real.exp (-s*t) : ℂ) * F n t) ν) ∧
      (∃ B : ℝ → ℝ, Integrable B ν ∧
        ∀ n, ∀ᵐ t ∂ν, ‖(Real.exp (-s*t) : ℂ) * F n t‖ ≤ B t) ∧
      Tendsto (fun n => ∫ t, (Real.exp (-s*t) : ℂ) * F n t ∂ν) atTop
        (𝓝 (-logDeriv d (-(s:ℂ))))) : HasTransform d H := by
  refine ⟨c,?_⟩
  filter_upwards [data] with s hs
  obtain ⟨i,⟨B,j,b⟩,l⟩ := hs
  have e : ∀ᵐ t ∂ν, Tendsto (fun n => (Real.exp (-s*t) : ℂ) * F n t) atTop
      (𝓝 ((Real.exp (-s*t) : ℂ) * H t)) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    exact (tr t ht).const_mul _
  have a := fun n => (i n).aestronglyMeasurable
  have p := tendsto_integral_of_dominated_convergence B a j b e
  refine ⟨j.mono' (aestronglyMeasurable_of_tendsto_ae _ a e) ?_,tendsto_nhds_unique p l⟩
  filter_upwards [e,ae_all_iff.mpr b] with t ht h
  exact le_of_tendsto ht.norm (Eventually.of_forall h)

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

def damped (U : ℝ → E →L[ℂ] E) (s t : ℝ) := (Real.exp (-s*t) : ℂ) • U t

variable [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

theorem hasTransform_of_trace (P : PartialTrace E) {U V : ℝ → E →L[ℂ] E}
    {d : ℂ → ℂ} {H : ℝ → ℂ} (c : ContinuousOn H (Ioi 0))
    (tr : ∀ t, 0 < t → Tendsto (fun n => P.tr n (U t - V t)) atTop (𝓝 (H t)))
    (data : ∀ᶠ s : ℝ in atTop, Integrable (damped U s) ν ∧ Integrable (damped V s) ν ∧
      (∃ B : ℝ → ℝ, Integrable B ν ∧
        ∀ n, ∀ᵐ t ∂ν, ‖(Real.exp (-s*t) : ℂ) * P.tr n (U t - V t)‖ ≤ B t) ∧
      Tendsto (fun n => P.tr n ((∫ t, damped U s t ∂ν) - ∫ t, damped V s t ∂ν))
        atTop (𝓝 (-logDeriv d (-(s:ℂ))))) : HasTransform d H := by
  refine hasTransform_of_observations (F := fun n t => P.tr n (U t - V t)) c tr ?_
  filter_upwards [data] with s hs
  obtain ⟨i,j,b,l⟩ := hs
  have e (n : ℕ) : (fun t => (Real.exp (-s*t) : ℂ) * P.tr n (U t - V t)) =
      (fun t => P.tr n (damped U s t - damped V s t)) := by
    funext t
    rw [damped,damped,← smul_sub,map_smul,smul_eq_mul]
  refine ⟨fun n => ?_,b,?_⟩
  · rw [e]
    exact (P.tr n).integrable_comp (i.sub j)
  refine l.congr' (Eventually.of_forall fun n => ?_)
  dsimp only
  rw [e,← integral_sub i j]
  exact ((P.tr n).integral_comp_comm (i.sub j)).symm

end Toda.Heat
