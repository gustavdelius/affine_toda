module

public import TodaHeat.LaplaceBridge
public import TodaHeat.LaplaceTracePhysical

/-! The concrete probes are finite sums of matrix entries. To pass to
the trace it therefore suffices to know Laplace integrals vector by vector. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set
open Toda.Modal (plane)
open Toda.Laplace (ν)
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [NormedSpace ℝ E]

def Observes (l : (E →L[ℂ] E) →L[ℂ] ℂ) : Prop :=
  ∀ (W : ℝ → E →L[ℂ] E) (R : E →L[ℂ] E),
    (∀ f, Integrable (fun t => W t f) ν ∧ (∫ t, W t f ∂ν) = R f) →
    Integrable (fun t => l (W t)) ν ∧ (∫ t, l (W t) ∂ν) = l R

theorem Observes.entry [CompleteSpace E] (x : E) (v : E →L[ℂ] ℂ) :
    Observes (v.comp (ContinuousLinearMap.apply ℂ E x)) := by
  intro W R h
  obtain ⟨i,e⟩ := h x
  exact ⟨v.integrable_comp i,(v.integral_comp_comm i).trans (congrArg v e)⟩

theorem Observes.sum {ι : Type*} (s : Finset ι)
    (l : ι → (E →L[ℂ] E) →L[ℂ] ℂ) (o : ∀ i, Observes (l i)) :
    Observes (∑ i ∈ s, l i) := by
  intro W R h
  have t (i : ι) (_ : i ∈ s) := (o i W R h).1
  simp only [sum_apply]
  exact ⟨integrable_finsetSum _ t,(integral_finsetSum _ t).trans
    (Finset.sum_congr rfl fun i _ => (o i W R h).2)⟩

variable {h : ℕ} [NeZero h]

theorem probe_observes {β : Type} (e : HilbertBasis β ℂ WaveL2) (s : Finset β) :
    Observes (probe e s h) := by
  have := Sheet.complete h
  exact Observes.sum _ _ fun i => Observes.sum _ _ fun j => Observes.entry _ _

theorem plane_observes (h : ℕ) [NeZero h] (n : ℕ) : Observes ((planeTrace h).tr n) := by
  unfold planeTrace
  exact probe_observes _ _

theorem hasTransform_of_plane {U V : ℝ → plane h →L[ℂ] plane h}
    {d : ℂ → ℂ} {H : ℝ → ℂ} (c : ContinuousOn H (Ioi 0))
    (tr : ∀ t, 0 < t → Tendsto (fun n => (planeTrace h).tr n (U t - V t)) atTop (𝓝 (H t)))
    (data : ∀ᶠ s : ℝ in atTop,
      (∃ B : ℝ → ℝ, Integrable B ν ∧
        ∀ n, ∀ᵐ t ∂ν, ‖(Real.exp (-s*t) : ℂ) * (planeTrace h).tr n (U t - V t)‖ ≤ B t) ∧
      ∃ R : plane h →L[ℂ] plane h,
        (∀ f, Integrable (fun t => (Real.exp (-s*t) : ℂ) • ((U t - V t) f)) ν ∧
          (∫ t, (Real.exp (-s*t) : ℂ) • ((U t - V t) f) ∂ν) = R f) ∧
        Tendsto (fun n => (planeTrace h).tr n R) atTop (𝓝 (-logDeriv d (-(s:ℂ))))) :
    HasTransform d H := by
  refine hasTransform_of_observations
    (F := fun n t => (planeTrace h).tr n (U t - V t)) c tr ?_
  filter_upwards [data] with s hs
  obtain ⟨b,R,r,l⟩ := hs
  have q (n : ℕ) := plane_observes h n
    (fun t => (Real.exp (-s*t) : ℂ) • (U t - V t)) R r
  simp only [map_smul,smul_eq_mul] at q
  exact ⟨fun n => (q n).1,b,l.congr' (Eventually.of_forall fun n => (q n).2.symm)⟩

end Toda.Heat
