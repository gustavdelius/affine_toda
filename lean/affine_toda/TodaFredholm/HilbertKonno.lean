module

public import TodaWell.Result
public import TodaFredholm.Hilbert

/-! On the common resolvent set the Birman–Schwinger factor has an explicit
inverse. The Konno–Kuroda formula and Hilbert–Schmidt cyclicity then compute
the trace of the resolvent difference on the auxiliary space. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Toda.Generation (Realizes)
open Toda.Sector (R)

section Banach
variable {E F : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup F] [NormedSpace ℂ F] {A B : E →ₗ.[ℂ] E} {G : E → E → Prop}
  {z : ℂ} {L : E →L[ℂ] F} {J : F →L[ℂ] E}

theorem birman_unit (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (r : -z ∈ B.resolventSet) (h : -z ∈ A.resolventSet) :
    IsUnit (1 + L.comp ((R B z).comp J)) := by
  have e (x y : E) : R A z y = x ↔ R B z (y - J (L x)) = x := by
    rw [← (Well.graph_criterion (S := R A z) q).mp (LinearPMap.isResolventAt_resolvent h),
      Riesz.shifted, sub_right_comm,
      (Well.graph_criterion (S := R B z) p).mp (LinearPMap.isResolventAt_resolvent r)]
  refine isUnit_iff_exists.mpr ⟨1 - L.comp ((R A z).comp J), ?_, ?_⟩
  · ext x
    change x - L (R A z (J x)) + L (R B z (J (x - L (R A z (J x))))) = x
    rw [map_sub J, (e _ (J x)).mp rfl, sub_add_cancel]
  · ext x
    change x + L (R B z (J x)) - L (R A z (J (x + L (R B z (J x))))) = x
    have t : R A z (J (x + L (R B z (J x)))) = R B z (J x) :=
      (e _ _).mpr (by rw [map_add J, add_sub_cancel_right])
    rw [t, add_sub_cancel_right]

theorem konno_difference (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (r : -z ∈ B.resolventSet) {T : F →L[ℂ] F}
    (l : (1 + L.comp ((R B z).comp J)) * T = 1)
    (u : T * (1 + L.comp ((R B z).comp J)) = 1) :
    R B z - R A z = ((R B z).comp J).comp (T.comp (L.comp (R B z))) := by
  have e : R A z = Riesz.konno L J (R B z) T :=
    LinearPMap.resolvent_eq_of_isResolventAt (Well.konno_inverse p q r (T := T)
      (fun x => DFunLike.congr_fun u x) (fun x => DFunLike.congr_fun l x))
  rw [e, Riesz.konno]
  exact sub_sub_cancel _ _

end Banach

variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {G : E → E → Prop} {z : ℂ} {L : E →L[ℂ] F} {J : F →L[ℂ] E}

theorem konno_trace (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (r : -z ∈ B.resolventSet) {T : F →L[ℂ] F}
    (l : (1 + L.comp ((R B z).comp J)) * T = 1)
    (u : T * (1 + L.comp ((R B z).comp J)) = 1)
    (a : HS (L.comp (R B z))) (b : HS ((R B z).comp J)) :
    Schatten.HasTrace (R B z - R A z)
      (Schatten.trace ((T.comp (L.comp (R B z))).comp ((R B z).comp J))) := by
  rw [konno_difference p q r l u]
  exact hs_trace b (hs_left T a)

end Toda.Fred
