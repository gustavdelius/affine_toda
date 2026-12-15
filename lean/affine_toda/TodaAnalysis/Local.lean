module

public import TodaAnalysis.Domain
public import Mathlib.Analysis.Calculus.IteratedDeriv.Defs

/-! Local analytic dependence in a normed space with bounded evaluation of
values and second derivatives. No bounded evaluation on L² is involved. -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open Toda.Jordan Filter Topology

variable {ι : Type*} {z : ℂ} {p : ℕ} {q : ι → ℝ → Taylor}

theorem normalized (d : ∀ i, Tails z p (q i)) (n : ℕ) (i : ι) (x : ℝ) :
    χ q n i x = iteratedDeriv n ((d i).u x) z / n.factorial := by
  have a := (d i).expansion x
  unfold χ
  rw [a.eq_formalMultilinearSeries a.analyticAt.hasFPowerSeriesAt,
    FormalMultilinearSeries.coeff_ofScalars]

/-- A local C² realization, allowed to vary with the base point.
Only the restriction of the realization to a neighbourhood of x matters. -/
structure LocalFamily (E : Type*) [NormedAddCommGroup E] [NormedSpace ℂ E]
    (u : ℝ → ℂ → ℂ) (z : ℂ) (x : ℝ) where
  F : ℂ → E
  an : AnalyticAt ℂ F z
  value : ℝ → E →L[ℂ] ℂ
  second : E →L[ℂ] ℂ
  df : ∀ w, DifferentiableAt ℝ (fun y => value y w) x
  dg : ∀ w, DifferentiableAt ℝ (deriv (fun y => value y w)) x
  ch : ∀ w, ContinuousAt (deriv (deriv (fun y => value y w))) x
  eval : ∀ w, deriv (deriv (fun y => value y w)) x = second w
  repr : ∃ U ∈ 𝓝 x, ∀ᶠ a in 𝓝 z, ∀ y ∈ U, value y (F a) = u y a

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {d : ∀ i, Tails z p (q i)}

theorem local_derivatives (i : ι) (x : ℝ) (l : LocalFamily E ((d i).u) z x) :
    (∀ n, DifferentiableAt ℝ (χ q n i) x ∧ DifferentiableAt ℝ (deriv (χ q n i)) x ∧
      ContinuousAt (deriv (deriv (χ q n i))) x) ∧
    HasFPowerSeriesAt (fun a => deriv (deriv (fun y => (d i).u y a)) x)
      (series (fun n => deriv (deriv (χ q n i)) x)) z := by
  obtain ⟨P,hP⟩ := l.an
  obtain ⟨U,hU,r⟩ := l.repr
  have near (n : ℕ) : (fun y => l.value y (P.coeff n)) =ᶠ[𝓝 x] χ q n i := by
    filter_upwards [hU] with y hy
    have eq := (mapped hP (l.value y)).eq_formalMultilinearSeries_of_eventually
      ((d i).expansion y) (r.mono fun _ h => h y hy)
    unfold χ
    rw [← eq, coeff]
  constructor
  · intro n
    exact ⟨(l.df _).congr_of_eventuallyEq (near n).symm,
      (l.dg _).congr_of_eventuallyEq (near n).deriv.symm, (l.ch _).congr (near n).deriv.deriv⟩
  · have eq : (fun n => deriv (deriv (χ q n i)) x) = fun n => l.second (P.coeff n) := by
      funext n
      exact (near n).deriv.deriv_eq.symm.trans (l.eval _)
    rw [eq]
    apply (mapped hP l.second).congr
    filter_upwards [r] with a ha
    have v : (fun y => l.value y (l.F a)) =ᶠ[𝓝 x] (fun y => (d i).u y a) :=
      Filter.Eventually.mono (eventually_mem_set.mpr hU) (fun y hy => ha y hy)
    exact (l.eval _).symm.trans v.deriv.deriv_eq

/-- Derive termwise spatial differentiation from local normed-space analyticity. -/
theorem classical_family [Fintype ι] {V : ℝ → ι → ι → ℂ}
    (l : ∀ i x, LocalFamily E ((d i).u) z x)
    (e : ∀ i x, ∀ᶠ a in 𝓝 z, op V a (fun j y => (d j).u y a) i x = 0) :
    ClassicalFamily V d := by
  have a := fun i x => local_derivatives (d := d) i x (l i x)
  exact ⟨fun n i x => ((a i x).1 n).1, fun n i x => ((a i x).1 n).2.1,
    fun n i => continuous_iff_continuousAt.mpr fun x => ((a i x).1 n).2.2,
    fun i x => (a i x).2, e⟩

end Toda.Domain
