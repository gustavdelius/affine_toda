module

public import TodaHeat.Evolution

/-! On the weak domain the semigroup preserves the graph and solves
the heat equation. The right derivative determines the integral of
the orbit, giving the two-sided time derivative at positive times. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set
open Toda.Heat (Evolution Op Potential)
open Toda.Modal (plane)
open Toda.WeakDomain (Graph)

theorem derivative_from_right {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] {p q : ℝ → E} (cp : ContinuousOn p (Ici 0))
    (cq : ContinuousOn q (Ici 0)) (r : ∀ x : ℝ, 0 < x → HasDerivWithinAt p (q x) (Ici x) x)
    {t : ℝ} (ht : 0 < t) : HasDerivAt p (q t) t := by
  have i (s : ℝ) (hs : 0 ≤ s) : IntervalIntegrable q volume 0 s := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hs]
    exact cq.mono Icc_subset_Ici_self
  have e (s : ℝ) (hs : 0 ≤ s) : p s = (∫ x in (0:ℝ)..s, q x) + p 0 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDeriv_right_of_le hs
      (cp.mono Icc_subset_Ici_self) (fun x hx => (r x hx.1).mono Ioi_subset_Ici_self)
      (i s hs),sub_add_cancel]
  have m := ContinuousOn.stronglyMeasurableAtFilter (μ := volume)
    isOpen_Ioi (cq.mono Ioi_subset_Ici_self) t ht
  have d := intervalIntegral.integral_hasDerivAt_right (i t ht.le) m
    (cq.continuousAt (Ici_mem_nhds ht))
  apply (d.add_const (p 0)).congr_of_eventuallyEq
  filter_upwards [Ici_mem_nhds ht] with s hs
  exact e s hs

variable {h : ℕ} [NeZero h] {W : Potential h} {U : ℝ → Op h}

theorem orbit_invariant (u : Evolution W U) {v f : plane h}
    (a : Graph W 0 v.val f.val) {t : ℝ} (ht : 0 < t) :
    Graph W 0 (U t v).val (U t f).val := by
  rw [u.graph]
  have d := ((U t).restrictScalars ℝ).hasFDerivAt.comp_hasDerivWithinAt 0 ((u.graph v f).mp a)
  have j : HasDerivWithinAt (fun s => U t (U s v)) (U t (-f)) (Ici 0) 0 := d
  rw [map_neg] at j
  refine j.congr_of_mem ?_ (mem_Ici.mpr le_rfl)
  intro s hs
  rcases (mem_Ici.mp hs).eq_or_lt with p|p
  · simp [← p,u.zero]
  change (U s * U t) v = (U t * U s) v
  rw [← u.law s t p ht,← u.law t s ht p,add_comm]

theorem orbit_derivative (u : Evolution W U) {v f : plane h}
    (a : Graph W 0 v.val f.val) {t : ℝ} (ht : 0 < t) :
    HasDerivAt (fun s => U s v) (-(U t f)) t ∧ Graph W 0 (U t v).val (U t f).val := by
  have := Sheet.complete h
  refine ⟨derivative_from_right (u.strong v) (u.strong f).neg ?_ ht,orbit_invariant u a ht⟩
  intro x hx
  have d := (u.graph _ _).mp (orbit_invariant u a hx)
  have m : MapsTo (fun s => s-x) (Ici x) (Ici 0) := fun _ hs => sub_nonneg.mpr hs
  have p := d.scomp_of_eq x (((hasDerivAt_id' x).sub_const x).hasDerivWithinAt) m
    (sub_self x).symm
  rw [one_smul] at p
  refine p.congr_of_mem ?_ (mem_Ici.mpr le_rfl)
  intro s hs
  change U s v = (U (s-x) * U x) v
  rcases (mem_Ici.mp hs).eq_or_lt with q|q
  · simp [← q,u.zero]
  rw [← u.law (s-x) x (sub_pos.mpr q) hx,sub_add_cancel]

end Toda.Generation
