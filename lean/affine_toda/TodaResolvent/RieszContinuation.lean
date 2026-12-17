module

public import TodaResolvent.RieszCompact
public import Mathlib.Topology.Connected.Basic

/-! Analytic Fredholm alternative on a connected parameter domain. One invertible value suffices. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]

theorem continuation {A : ℂ → E →L[ℂ] E} {U : Set ℂ} (u : IsPreconnected U)
    (a : AnalyticOnNhd ℂ A U) (c : ∀ z ∈ U, IsCompactOperator (A z - 1 : E →L[ℂ] E))
    (p : ∃ z ∈ U, IsUnit (A z)) : ∀ z ∈ U, Regular A z := by
  let V := {z | IsUnit (A z)}
  have r (z : ℂ) (hz : z ∈ U) (h : z ∈ closure V) : Regular A z := by
    by_cases e : IsUnit (A z)
    · exact regular_point (a z hz) e
    refine compact_inverse (a z hz) (frequently_nhdsWithin_iff.mpr ?_) (c z hz)
    refine (mem_closure_iff_frequently.mp h).mono ?_
    intro w hw
    refine ⟨hw, ?_⟩
    intro eq
    change w = z at eq
    subst w
    exact e hw
  have i (z : ℂ) (hz : z ∈ U) (h : z ∈ closure V) : z ∈ interior (closure V) := by
    apply mem_interior_iff_mem_nhds.mpr
    have q := eventually_nhdsWithin_iff.mp (r z hz h).1
    filter_upwards [q] with w hw
    by_cases e : w = z
    · exact e.symm ▸ h
    exact subset_closure (hw e)
  obtain ⟨w,hw,pw⟩ := p
  have s : U ⊆ interior (closure V) := by
    apply u.subset_of_closure_inter_subset isOpen_interior
      ⟨w,hw,i w hw (subset_closure pw)⟩
    rintro z ⟨h,hz⟩
    exact i z hz (closure_minimal interior_subset isClosed_closure h)
  exact fun z hz => r z hz (interior_subset (s hz))

end Toda.Riesz
