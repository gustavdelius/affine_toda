module

public import TodaHeat.HeatTrace
public import TodaHeat.PhaseClass
public import TodaHeat.LaplaceTraceFinite
public import TodaHeat.LaplaceTracePhysical
public import TodaHeat.LaplacePositive
public import TodaHeat.LaplaceAsymptotic
public import TodaHeat.GaussExamples

/-! Two equivalent forms of the relative heat trace of a cyclic soliton.
Trace class is expressed by the bounded finite-rank pairing. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}
open Toda.Modal (plane modes nonsingular)
open Toda.FreeMode (H project assemble)
open Toda.CyclicLimit (first second kernel good finite)
open Toda.WeakDomain (State Graph)
open Toda.Weight (Aux)
open Toda.Gauss (column_action)
open Set
open scoped FourierTransform
open Toda.Laplace (ν)
variable {U V : ℝ → Op h} {W : Potential h}

def HasTrace (A : Op h) (l : ℂ) : Prop :=
  TraceClass A ∧ ∀ P : PartialTrace (plane h), Tendsto (fun n => P.tr n A) atTop (𝓝 l)

theorem HasTrace.unique {A : Op h} {x y : ℂ} (p : HasTrace A x) (q : HasTrace A y) : x = y :=
  tendsto_nhds_unique (p.2 (planeTrace h)) (q.2 (planeTrace h))

theorem spectral_heat (m : ℝ) (a : ZMod h) {t : ℝ} (ht : 0 < t) :
    Phase.spectral m a t = heat m a t := by
  rw [Phase.spectral_eq m a ht,ofReal_sum,heat]

theorem positive (hm : 0 < m) (ha : a ≠ 0) {t : ℝ} (ht : 0 < t) :
    (heat m a t).im = 0 ∧ 0 < (heat m a t).re := by
  rw [heat,← ofReal_sum,ofReal_im,ofReal_re]
  exact ⟨rfl,strictly_positive hm ha ht⟩

theorem limit (hm : 0 < m) (ha : a ≠ 0) : Tendsto (heat m a) atTop (𝓝 1) := by
  unfold heat
  simpa only [ofReal_sum,ofReal_one,Function.comp_def] using
    (continuous_ofReal.tendsto _).comp (large_time hm ha)

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem resolvent_trace (hs : 0 < s) :
    ∃ R S : Op h, Resolves (Regular.matrix m a ξ) (-(s:ℂ)) R ∧
      Resolves (vacuum h m) (-(s:ℂ)) S ∧
      HasTrace (R-S) (-logDeriv (determinant m a ξ) (-(s:ℂ))) := by
  obtain ⟨R,S,p,q,_⟩ := resolvents hm ha reg hs
  have e := fun P => relative hm ha reg P hs p q
  exact ⟨R,S,p,q,class_of_limit (planeTrace h) e,e⟩

variable (u : Evolution (Regular.matrix m a ξ) U) (v : Evolution (vacuum h m) V)
    {t : ℝ} (ht : 0 < t)
include u v ht

theorem cyclic : HasTrace (U t - V t) (heat m a t) := by
  have e := fun P => heat_trace hm ha reg P u v ht
  exact ⟨class_of_limit (planeTrace h) e,e⟩

theorem continuum : HasTrace (U t - V t) (Phase.spectral m a t) := by
  rw [spectral_heat m a ht]
  exact cyclic hm ha reg u v ht

theorem error_function :
    HasTrace (U t - V t) (↑(∑ M ∈ Phase.masses h m, ∑ w ∈ Phase.widths m a M,
      (Phase.order m a M (Phase.point (M*w)) : ℝ) *
        Real.exp (-t*M^2*(1-w^2)) * Gauss.erf (M*w*Real.sqrt t)) : ℂ) := by
  rw [← Phase.spectral_erf a hm ht]
  exact continuum hm ha reg u v ht

end Toda.Heat
