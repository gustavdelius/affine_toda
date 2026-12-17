module

public import TodaResolvent.RieszContour

/-! Birman–Schwinger and Konno–Kuroda for a graph perturbed by a bounded product. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℂ F]
variable (G : E → E → Prop) (L : E →L[ℂ] F) (B : F →L[ℂ] E)
    (S : E →L[ℂ] E) (T : F →L[ℂ] F)

def shifted (x y : E) := G x (y - B (L x))

def birman : F →L[ℂ] F := ContinuousLinearMap.id ℂ F + L.comp (S.comp B)

def konno : E →L[ℂ] E := S - S.comp (B.comp (T.comp (L.comp S)))

theorem eigen (h : ∀ x y, G x y ↔ S y = x) :
    (∃ x, x ≠ 0 ∧ shifted G L B x 0) ↔ (∃ t, t ≠ 0 ∧ birman L B S t = 0) := by
  simp only [shifted, h, zero_sub, map_neg, birman, add_apply,
    ContinuousLinearMap.id_apply, ContinuousLinearMap.comp_apply]
  constructor
  · rintro ⟨x,nx,e⟩
    refine ⟨L x, ?_, ?_⟩
    · intro a
      rw [a, map_zero, map_zero, neg_zero] at e
      exact nx e.symm
    · have eq := congrArg L e
      rw [map_neg] at eq
      exact eq_neg_iff_add_eq_zero.mp eq.symm
  · rintro ⟨t,nt,e⟩
    refine ⟨S (B t), ?_, ?_⟩
    · intro a
      rw [a, map_zero, add_zero] at e
      exact nt e
    · rw [eq_neg_iff_add_eq_zero.mpr ((add_comm _ _).trans e), map_neg, map_neg, neg_neg]

theorem solution
    (left : Function.LeftInverse T (birman L B S))
    (right : Function.RightInverse T (birman L B S)) (a x : E) :
    S (a - B (L x)) = x ↔ konno L B S T a = x := by
  change _ ↔ S a - S (B (T (L (S a)))) = x
  rw [map_sub]
  constructor
  · intro e
    have q : birman L B S (L x) = L (S a) := by
      change L x + L (S (B (L x))) = _
      rw [← map_add, (sub_eq_iff_eq_add.mp e).symm]
    rw [← q, left, e]
  · intro e
    have q := right (L (S a))
    change T (L (S a)) + L (S (B (T (L (S a))))) = L (S a) at q
    have t := congrArg L e
    rw [map_sub, sub_eq_iff_eq_add.mpr q.symm] at t
    rw [← t, e]

theorem perturbed {G : E → E → Prop} {R : ℂ → E →L[ℂ] E} {z : ℂ}
    (inv : ℂ → F →L[ℂ] F) (h : Resolves G R z)
    (both : ∀ᶠ w in 𝓝[≠] z, Function.LeftInverse (inv w) (birman L B (R w)) ∧
      Function.RightInverse (inv w) (birman L B (R w))) :
    Resolves (shifted G L B) (fun w => konno L B (R w) (inv w)) z := by
  filter_upwards [h,both] with w hw hb
  intro x y
  rw [shifted,hw, sub_right_comm]
  exact solution L B _ _ hb.1 hb.2 _ _

theorem konno_meromorphic [CompleteSpace E] [CompleteSpace F] {R : ℂ → E →L[ℂ] E} {z : ℂ}
    {inv : ℂ → F →L[ℂ] F} (a : AnalyticAt ℂ R z) (m : MeromorphicAt inv z) :
    MeromorphicAt (fun w => konno L B (R w) (inv w)) z := by
  have h : MeromorphicAt (fun w => (R w).comp (B.comp ((inv w).comp (L.comp (R w))))) z := by
    obtain ⟨n,d⟩ := m
    refine ⟨n, ?_⟩
    have e : (fun w => (w-z)^n • (R w).comp (B.comp ((inv w).comp (L.comp (R w))))) =
        (fun w => (R w).comp (B.comp (((w-z)^n • inv w).comp (L.comp (R w))))) := by
      funext w
      rw [ContinuousLinearMap.smul_comp, ContinuousLinearMap.comp_smul, ContinuousLinearMap.comp_smul]
    rw [e, analyticAt_iff_eventually_differentiableAt]
    filter_upwards [a.eventually_analyticAt, d.eventually_analyticAt] with w hw dw
    have dr := hw.differentiableAt
    exact dr.clm_comp ((differentiableAt_const _).clm_comp
      (dw.differentiableAt.clm_comp ((differentiableAt_const _).clm_comp dr)))
  exact a.meromorphicAt.sub h

end Toda.Riesz
