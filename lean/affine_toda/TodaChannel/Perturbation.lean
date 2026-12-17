module

public import TodaChannel.Net
public import TodaSector.Perturbation

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

open Toda.Generation (Realizes CZero)

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {P : E →ₗ.[ℂ] E} {μ v : ℝ} {ι : Type} [Fintype ι]

/-- Construct the two semigroups and reduce the heat formula to the one-point
trace ideal condition and the two determinant identities. -/
theorem perturbation_count (p : IsSelfAdjoint P) (l : 0 ≤ μ) (lb : Floor P μ)
    (D : E →L[ℂ] E) (bd : ‖D‖ ≤ v) (m : ι → ℝ) (C : ι → Channels) :
    ∃ (A B : E →ₗ.[ℂ] E) (U V : ℝ → E →L[ℂ] E),
      Realizes (fun x y => graph P x (y - D x)) A ∧ Realizes (graph P) B ∧
      CZero (fun x y => graph P x (y - D x)) U ∧ CZero (graph P) V ∧
      Sectorial A (μ-v) v ∧ Sectorial B (μ-v) v ∧
      ∀ (w : ℂ), w ∉ halfStrip (μ-v) v → Summable (R B w - R A w).singularValue →
      ∀ d, Factorizes m (transmission ∘ C) d → LogIdentity m A B d →
      ∀ t : ℝ, 0 < t → Schatten.HasTrace (U t - V t) (∑ i, contribution (m i) t (C i)) := by
  have hv := (norm_nonneg _).trans bd
  obtain ⟨A,U,f,u,s,_⟩ := bounded_perturbation p l lb D bd
  obtain ⟨B,V,g,j,r,_⟩ := bounded_perturbation p l lb 0
    (by simpa using hv : ‖(0 : E →L[ℂ] E)‖ ≤ v)
  simp only [zero_apply,sub_zero] at g j
  refine ⟨A,B,U,V,f,g,u,j,s,r,?_⟩
  intro w hw h d fac hd t ht
  exact net_count s r (s.inverse w hw).1 (r.inverse w hw).1 h f u g j C fac hd ht

end Toda.Channel
