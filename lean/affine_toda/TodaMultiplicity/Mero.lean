module

public import TodaFredholm.Local
public import TodaFredholm.HilbertKonno
public import TodaResolvent.RieszResolvent

/-! The analytic Fredholm alternative for the actual generator resolvent.
Compactness at the centre is enough. The graph of the negative generator
shifted by z agrees with the relation used for the Riesz projection. -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Toda.Fred
open Toda.Sector (R)
open Toda.Generation (Realizes)

variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G H : E → E → Prop} {w z : ℂ}

theorem free_analytic (r : -z ∈ B.resolventSet) : AnalyticAt ℂ (R B) z := by
  apply Complex.analyticAt_iff_eventually_differentiableAt.mpr
  exact (free_near r).mono fun _ u => (Sector.deriv_R u).differentiableAt

omit [CompleteSpace E] in
theorem resolves (q : Realizes H A) (a : ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) :
    Riesz.Resolves (fun x y => H x (y + z • x)) (R A) z := by
  filter_upwards [a] with v hv
  intro x y
  have e := (Well.graph_criterion (S := R A v) q).mp (LinearPMap.isResolventAt_resolvent hv)
  rw [← e, sub_smul, neg_smul, sub_neg_eq_add]
  have h : y - (v • x - z • x) + v • x = y + z • x := by abel
  rw [h]

variable (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
  (h : Ideals B L J w) (r : -z ∈ B.resolventSet)
include p q h r

theorem birman_regular (a : ∃ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) :
    Riesz.Regular (fun x => Riesz.birman L J (R B x)) z := by
  apply Riesz.compact_inverse (Riesz.analytic_birman L J (free_analytic r))
  · exact (a.and_eventually ((free_near r).filter_mono nhdsWithin_le_nhds)).mono
      fun _ u => birman_unit p q u.2 u.1
  · change IsCompactOperator (1 + L.comp ((R B z).comp J) - 1 : F →L[ℂ] F)
    rw [add_sub_cancel_left]
    exact ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top
      (ContinuousLinearMap.nuclearENorm_ne_top_iff_summable _ |>.mpr (h.move r).nuclear)

theorem frequent_regular (a : ∃ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) :
    ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet := by
  filter_upwards [(birman_regular p q h r a).1,(free_near r).filter_mono nhdsWithin_le_nhds]
    with x u b
  exact Well.birman_resolvent p q b u

theorem meromorphic (a : ∀ᶠ x in 𝓝[≠] z, -x ∈ A.resolventSet) :
    MeromorphicAt (R A) z := by
  have f := birman_regular p q h r a.frequently
  refine (Riesz.konno_meromorphic L J (free_analytic r) f.2).congr ?_
  filter_upwards [f.1,(free_near r).filter_mono nhdsWithin_le_nhds] with x u b
  exact (LinearPMap.resolvent_eq_of_isResolventAt
    (Well.konno_inverse p q b (T := Ring.inverse (Riesz.birman L J (R B x)))
      (fun y => DFunLike.congr_fun (Ring.inverse_mul_cancel _ u) y)
      (fun y => DFunLike.congr_fun (Ring.mul_inverse_cancel _ u) y))).symm

end Toda.Mult
