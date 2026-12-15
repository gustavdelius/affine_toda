module

public import TodaResolvent.RieszFredholm
public import TodaResolvent.RieszCompact

/-! Building the meromorphic resolvent from an analytic free inverse and a compact Hilbert space Birman–Schwinger family. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

variable {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
    (G : E → E → Prop) (L : E →L[ℂ] F) (B : F →L[ℂ] E)
    {R : ℂ → E →L[ℂ] E} {z : ℂ}

def resolvent (R : ℂ → E →L[ℂ] E) (w : ℂ) :=
  konno L B (R w) (Ring.inverse (birman L B (R w)))

theorem analytic_birman (a : AnalyticAt ℂ R z) :
    AnalyticAt ℂ (fun w => birman L B (R w)) z := by
  apply analyticAt_iff_eventually_differentiableAt.mpr
  filter_upwards [a.eventually_analyticAt] with w hw
  exact (differentiableAt_const _).add ((differentiableAt_const _).clm_comp
    (hw.differentiableAt.clm_comp (differentiableAt_const _)))

theorem resolvent_regular (a : AnalyticAt ℂ R z) (h : Resolves G R z)
    (c : IsCompactOperator (L.comp ((R z).comp B)))
    (u : ∃ᶠ w in 𝓝[≠] z, IsUnit (birman L B (R w))) :
    Resolves (shifted G L B) (resolvent L B R) z ∧ MeromorphicAt (resolvent L B R) z := by
  have k : IsCompactOperator (birman L B (R z) - 1 : F →L[ℂ] F) := by
    change IsCompactOperator (1 + L.comp ((R z).comp B) - 1 : F →L[ℂ] F)
    rwa [add_sub_cancel_left]
  have t := compact_inverse (analytic_birman L B a) u k
  refine ⟨?_,konno_meromorphic L B a t.2⟩
  apply perturbed L B _ h
  filter_upwards [t.1] with w hw
  constructor
  · exact fun x => congrArg (fun P : F →L[ℂ] F => P x) (Ring.inverse_mul_cancel _ hw)
  · exact fun x => congrArg (fun P : F →L[ℂ] F => P x) (Ring.mul_inverse_cancel _ hw)

theorem resolvent_isolated (a : AnalyticAt ℂ R z) (h : Resolves G R z)
    (c : ∀ᶠ w in 𝓝 z, IsCompactOperator (L.comp ((R w).comp B)))
    (no : ∃ᶠ w in 𝓝[≠] z, ¬ ∃ x, x ≠ 0 ∧ shifted G L B x ((w-z) • x)) :
    Resolves (shifted G L B) (resolvent L B R) z ∧ MeromorphicAt (resolvent L B R) z := by
  apply resolvent_regular G L B a h c.self_of_nhds
  refine (no.and_eventually (h.and (c.filter_mono nhdsWithin_le_nhds))).mono ?_
  rintro w ⟨nw,hw,cw⟩
  let G' := fun x y => G x (y + (w-z) • x)
  have e : ∀ x y, G' x y ↔ R w y = x := by
    intro x y
    unfold G'
    rw [hw,add_sub_cancel_right]
  by_contra n
  obtain ⟨x,nx,hx⟩ := (fredholm G' L B (R w) e cw).mpr n
  apply nw
  exact ⟨x,nx,by simpa only [shifted,G',zero_sub,neg_add_eq_sub] using hx⟩

end Toda.Riesz
