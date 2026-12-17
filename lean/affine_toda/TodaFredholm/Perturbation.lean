module

public import TodaFredholm.Local
public import TodaFredholm.FirstLog
public import TodaFredholm.HilbertEigen
public import TodaFredholm.FirstAnalytic
public import Mathlib.Analysis.Calculus.FDeriv.CompCLM

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

variable [SecondCountableTopology F]

theorem Ideals.analytic (h : Ideals B L J w) (r : -z ∈ B.resolventSet) :
    AnalyticAt ℂ (delta B L J) z := by
  obtain ⟨M,b⟩ := (h.move r).local_bound
  refine analytic_limit ?_ b
  filter_upwards [free_near r] with x hx
  exact (differentiableAt_const L).clm_comp
    ((Sector.deriv_R hx).differentiableAt.clm_comp (differentiableAt_const J))

variable (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
include p q

theorem regular (h : Ideals B L J w) (r : -z ∈ B.resolventSet) :
    delta B L J z ≠ 0 ↔ -z ∈ A.resolventSet := by
  rw [delta,det_unit (h.move r).nuclear]
  exact ⟨Well.birman_resolvent p q r,birman_unit p q r⟩

theorem zero_iff (h : Ideals B L J w) (r : -z ∈ B.resolventSet) :
    delta B L J z = 0 ↔ ∃ x : A.domain, (x : E) ≠ 0 ∧ A x = (-z) • (x : E) :=
  det_eigen p q r (h.move r).nuclear

/-- With the sign conventions of the generators A and B, this is
tr(R₀(z) − R(z)) = d′(z)/d(z). -/
theorem resolvent_trace (h : Ideals B L J w) (r : -z ∈ B.resolventSet)
    (a : -z ∈ A.resolventSet) :
    Schatten.HasTrace (R B z - R A z) (logDeriv (delta B L J) z) := by
  have k := h.move r
  obtain ⟨T,l,u⟩ := isUnit_iff_exists.mp (birman_unit p q r a)
  unfold delta
  rw [log_deriv r k.nuclear k.left k.right l u]
  exact konno_trace p q r l u k.left k.right

theorem log_identity (h : Ideals B L J w) {ι : Type} (m : ι → ℝ) :
    Channel.LogIdentity m A B (delta B L J) :=
  fun _ _ a r _ => (resolvent_trace p q h r a).value

end Toda.Fred
