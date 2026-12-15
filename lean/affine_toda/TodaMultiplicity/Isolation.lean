module

public import TodaMultiplicity.Sheet
public import Mathlib.Analysis.Complex.Convex
public import Mathlib.Analysis.Convex.PathConnected
public import Mathlib.Analysis.Analytic.IsolatedZeros

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
open Toda.Fred
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

open Toda.Sector (Floor bounded_perturbation halfStrip)
variable {P : E →ₗ.[ℂ] E} {m : ℝ}

theorem slit_connected (m : ℝ) : IsPreconnected {x : ℂ | (m:ℂ)^2 - x ∈ slitPlane} := by
  have c := (starConvex_one_slitPlane.isPathConnected
    (show (1:ℂ) ∈ slitPlane by simp)).isConnected.isPreconnected
  have e : {x : ℂ | (m:ℂ)^2 - x ∈ slitPlane} =
      (fun x => (m:ℂ)^2 - x) '' slitPlane := by
    ext x
    constructor
    · intro hx
      exact ⟨_,hx,sub_sub_cancel _ _⟩
    · rintro ⟨y,hy,rfl⟩
      show (m:ℂ)^2 - ((m:ℂ)^2 - y) ∈ slitPlane
      rwa [sub_sub_cancel]
  rw [e]
  exact c.image _ (continuous_const.sub continuous_id).continuousOn

omit [CompleteSpace F] in
/-- A sufficiently far left real point is regular for the perturbation. -/
theorem left_regular (p : IsSelfAdjoint P) (lb : Floor P (m^2))
    (L : E →L[ℂ] F) (J : F →L[ℂ] E) :
    ∃ x : ℂ, (m:ℂ)^2 - x ∈ slitPlane ∧ -x ∈ (-(perturbed P L J)).resolventSet := by
  let v := ‖J.comp L‖
  obtain ⟨D,_,g,_,s,_⟩ := bounded_perturbation p (sq_nonneg m) lb (J.comp L) (v := v) le_rfl
  let x : ℂ := ↑(m^2-v-1 : ℝ)
  have a : x ∉ halfStrip (m^2-v) v := by
    intro hx
    exact (sub_lt_self (m^2-v) zero_lt_one).not_ge (by simpa only [x,ofReal_re] using hx.1)
  have b : (m:ℂ)^2 - x ∈ slitPlane := by
    unfold x
    rw [← ofReal_pow,← ofReal_sub,ofReal_mem_slitPlane]
    linarith [show 0 ≤ v from norm_nonneg _]
  have eq := (Well.graph_criterion (S := R D x) (z := x) g).mp
    (LinearPMap.isResolventAt_resolvent (s.inverse x a).1)
  exact ⟨x,b,((Well.graph_criterion (S := R D x) (z := x)
    (perturbed_graph P L J)).mpr eq).mem_resolventSet⟩

variable [SecondCountableTopology F]
  (p : IsSelfAdjoint P) (lb : Floor P (m^2))
  (h : Ideals (-P) L J w) (s : (m:ℂ)^2 - z ∈ slitPlane)
include p lb h s

theorem isolated_slit : ∀ᶠ x in 𝓝[≠] z, -x ∈ (-(perturbed P L J)).resolventSet := by
  let S := {x : ℂ | (m:ℂ)^2 - x ∈ slitPlane}
  have b (x : ℂ) (hx : x ∈ S) := LinearPMap.mem_resolventSet_neg_iff.mpr
    (vacuum p lb (z := x) hx)
  have d : AnalyticOnNhd ℂ (delta (-P) L J) S := fun x hx => h.analytic (b x hx)
  have n : ∀ᶠ x in 𝓝[≠] z, delta (-P) L J x ≠ 0 := by
    by_contra f
    have u : ∃ᶠ x in 𝓝[≠] z, delta (-P) L J x = 0 := f
    have e := d.eqOn_zero_of_preconnected_of_frequently_eq_zero (slit_connected m) s u
    obtain ⟨x,hx,u⟩ := left_regular p lb L J
    exact ((regular (free_graph P) (perturbed_graph P L J) h (b x hx)).mpr u) (e hx)
  filter_upwards [n,(free_near (b z s)).filter_mono nhdsWithin_le_nhds] with x nx bx
  exact (regular (free_graph P) (perturbed_graph P L J) h bx).mp nx

end Toda.Mult
