module

public import TodaSpectral.Jordan

/-! Transfer of the right decay hypothesis to Taylor coefficients.
D represents a space of decaying functions, E a local comparison space. -/
@[expose] public section
noncomputable section
namespace Toda.Jordan
open Filter Topology

variable {D E : Type*} [NormedAddCommGroup D] [NormedSpace ℂ D]
    [NormedAddCommGroup E] [NormedSpace ℂ E] {z : ℂ}

theorem initial_zeros {F : ℂ → E} (h : AnalyticAt ℂ F z) (n : ℕ) :
    ∃ q : FormalMultilinearSeries ℂ ℂ E,
      HasFPowerSeriesAt (fun w => (w-z)^n • F w) q z ∧
      (∀ j < n, q.coeff j = 0) ∧ q.coeff n = F z := by
  induction n with
  | zero =>
    obtain ⟨q,hq⟩ := h
    exact ⟨q, by simpa using hq, fun j hj => (Nat.not_lt_zero j hj).elim,
      hq.coeff_zero 1⟩
  | succ n ih =>
    obtain ⟨q,hq,e,d⟩ := ih
    refine ⟨series (shift q.coeff), ?_, ?_, ?_⟩
    · simpa only [pow_succ', mul_smul, ContinuousLinearMap.id_apply] using
        shifted hq (ContinuousLinearMap.id ℂ E)
    · intro j hj
      cases j with
      | zero => rw [coeff]; rfl
      | succ j => rw [coeff]; exact e j (Nat.lt_of_succ_lt_succ hj)
    · rw [coeff]
      exact d

/-- R2 with analytic remainder r. Every pre-edge coefficient belongs to
the image of the decaying space. The edge is a nonzero multiple of G(z)
modulo that space, including when n = 0. -/
theorem transfer {u G : ℂ → E} {X : ℂ → ℂ} {r : ℂ → D}
    {q : FormalMultilinearSeries ℂ ℂ E} {n : ℕ} (J : D →L[ℂ] E)
    (hu : HasFPowerSeriesAt u q z) (hg : AnalyticAt ℂ G z)
    (hx : AnalyticAt ℂ X z) (ho : analyticOrderAt X z = n)
    (hr : AnalyticAt ℂ r z) (he : ∀ᶠ w in 𝓝 z, u w = J (r w) + X w • G w) :
    (∀ j < n, ∃ v, q.coeff j = J v) ∧
      ∃ c : ℂ, c ≠ 0 ∧ ∃ v, q.coeff n = J v + c • G z := by
  obtain ⟨g,ga,gn,ge⟩ := hx.analyticOrderAt_eq_natCast.mp ho
  obtain ⟨s,hs⟩ := hr
  obtain ⟨t,ht,e,d⟩ := initial_zeros (ga.smul hg) n
  have eq := hu.eq_formalMultilinearSeries_of_eventually ((mapped hs J).add ht) (by
    filter_upwards [he, ge] with w hw ew
    simp only [Pi.add_apply, hw, ew, smul_eq_mul, mul_smul]
    rfl)
  have co (j : ℕ) : q.coeff j = J (s.coeff j) + t.coeff j := by
    rw [eq, ← coeff (fun n => J (s.coeff n)) j]
    rfl
  constructor
  · intro j hj
    exact ⟨s.coeff j, by rw [co, e j hj, add_zero]⟩
  · exact ⟨g z, gn, s.coeff n, by rw [co, d]; rfl⟩

end Toda.Jordan
