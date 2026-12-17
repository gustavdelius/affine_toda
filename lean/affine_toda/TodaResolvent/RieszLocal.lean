module

public import TodaResolvent.RieszUpdate

/-! Local analytic Fredholm theorem for a finitely regularizable analytic family. A choice between two scalars keeps invertible values arbitrarily close throughout the induction. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

variable {A : ℂ → E →L[ℂ] E} {z : ℂ}

theorem regular_point (a : AnalyticAt ℂ A z) (h : IsUnit (A z)) : Regular A z := by
  have p : ∀ᶠ w in 𝓝 z, IsUnit (A w) :=
    a.continuousAt.eventually (Units.isOpen.mem_nhds h)
  have q : AnalyticAt ℂ Ring.inverse (A z) := analyticAt_inverse h.unit
  exact ⟨p.filter_mono nhdsWithin_le_nhds, (q.comp a).meromorphicAt⟩

theorem choose_update (u : E) (l : E →L[ℂ] ℂ) (C : E →L[ℂ] E)
    (p : IsUnit (A z + l.smulRight u + C))
    (h : ∃ᶠ w in 𝓝[≠] z, IsUnit (A w)) :
    ∃ v : E, IsUnit (A z + l.smulRight v + C) ∧
      ∃ᶠ w in 𝓝[≠] z, IsUnit (A w + l.smulRight v) := by
  have ct : Continuous (fun t : ℂ => A z + t • (l.smulRight u) + C) :=
    (continuous_const.add (continuous_id.smul continuous_const)).add continuous_const
  have e : ∀ᶠ t in 𝓝 (1:ℂ), IsUnit (A z + t • (l.smulRight u) + C) :=
    ct.continuousAt.eventually (Units.isOpen.mem_nhds (by
      change IsUnit (A z + (1:ℂ) • l.smulRight u + C)
      rwa [one_smul]))
  obtain ⟨t,q,ne⟩ := ((e.filter_mono nhdsWithin_le_nhds).and
    (self_mem_nhdsWithin : ∀ᶠ t in 𝓝[≠] (1:ℂ), t ∈ ({1} : Set ℂ)ᶜ)).exists
  have k : t • l.smulRight u = l.smulRight (t • u) := by
    ext x
    simp only [smul_apply,ContinuousLinearMap.smulRight_apply,smul_comm t]
  rw [k] at q
  have r := h.mono fun _ hw => distinct_updates u l hw (show t ≠ 1 from ne)
  rcases frequently_or_distrib.mp r with g|g
  · exact ⟨_,q,g⟩
  · rw [one_smul] at g
    exact ⟨u,p,g⟩

theorem local_inverse {ι : Type*} (s : Finset ι) (u : ι → E) (l : ι → E →L[ℂ] ℂ)
    (a : AnalyticAt ℂ A z) (h : ∃ᶠ w in 𝓝[≠] z, IsUnit (A w))
    (p : IsUnit (A z + ∑ i ∈ s, (l i).smulRight (u i))) : Regular A z := by
  classical
  induction s using Finset.induction_on generalizing A with
  | empty => exact regular_point a (by simpa using p)
  | @insert i s hi ih =>
    rw [Finset.sum_insert hi,← add_assoc] at p
    obtain ⟨v,q,g⟩ := choose_update (u i) (l i) _ p h
    let B := fun w => A w + (l i).smulRight v
    have b : AnalyticAt ℂ B z := a.add analyticAt_const
    have t := ih b g q
    have e : (fun w => B w + (l i).smulRight (-v)) = A := by
      funext w
      ext x
      simp [B,add_apply]
    have r : ∃ᶠ w in 𝓝[≠] z, IsUnit (B w + (l i).smulRight (-v)) := by
      exact h.mono fun w hw => (congrArg IsUnit (congrFun e w)).mpr hw
    rw [← e]
    exact regular_update _ _ t r

end Toda.Riesz
