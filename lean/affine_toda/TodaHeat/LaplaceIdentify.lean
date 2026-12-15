module

public import TodaHeat.LaplaceComparison
public import TodaHeat.LaplaceFourier

/-! The relative trace is determined by positive real resolvent data
and one vertical line. No time-domain trace bound is assumed. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set
open scoped FourierTransform
open Toda.Laplace (ν)
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
  [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E]

theorem identify_trace (P : PartialTrace E) {U : ℝ → E →L[ℂ] E} {c : ℝ}
    {G T : ℝ → ℂ} {d : ℂ → ℂ} (a : HasTransform d T)
    (u : ContinuousOn U (Ioi 0)) (i : Integrable (dampedSquare U c))
    (l : ∀ y, Tendsto (fun n => P.tr n (𝓕 (dampedSquare U c) y)) atTop (𝓝 (G y)))
    (b : ∃ B : ℝ → ℝ, Integrable B ∧ ∀ n y, ‖P.tr n (𝓕 (dampedSquare U c) y)‖ ≤ B y)
    (r : ∀ᶠ s : ℝ in atTop, Integrable (damped U s) ν ∧
      Tendsto (fun n => P.tr n (∫ t, damped U s t ∂ν)) atTop
        (𝓝 (-logDeriv d (-(s:ℂ))))) :
    ∀ t, 0 < t → Tendsto (fun n => P.tr n (U t)) atTop (𝓝 (T t)) := by
  obtain ⟨H,h,p,C,q⟩ := fourier_trace P u i l b
  have e : EqOn H T (Ioi 0) := by
    refine compare_observations (F := fun n t => P.tr n (U t)) h a.1 p q ?_
    filter_upwards [r,a.2] with s rs w
    have v (n : ℕ) : weighted (fun t => P.tr n (U t)) s = fun t => P.tr n (damped U s t) := by
      funext t
      rw [weighted,damped,map_smul,smul_eq_mul]
    refine ⟨w.1,fun n => ?_,?_⟩
    · rw [v]
      exact (P.tr n).integrable_comp rs.1
    have z : (∫ t, weighted T s t ∂ν) = -logDeriv d (-(s:ℂ)) := w.2
    rw [z]
    refine rs.2.congr' (Eventually.of_forall fun n => ?_)
    dsimp only
    rw [v]
    exact ((P.tr n).integral_comp_comm rs.1).symm
  intro t ht
  rw [← e ht]
  exact p t ht

end Toda.Heat
