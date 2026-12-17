module

public import TodaChannel.Net
public import TodaResolvent.RieszBirman

/-! The Konno–Kuroda update gives an actual bounded inverse of the generator shift. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Toda.Generation (Realizes)
open Toda.Sector (R)

variable {E F : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup F] [NormedSpace ℂ F] {A B : E →ₗ.[ℂ] E} {G : E → E → Prop}
  {z : ℂ} {S : E →L[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E}

theorem graph_criterion (p : Realizes G B) :
    B.IsResolventAt (-z) S ↔ ∀ x y, G x (y - (-z) • x) ↔ S y = x := by
  constructor
  · intro r x y
    rw [p,neg_sub]
    constructor
    · rintro ⟨hx,e⟩
      have t := r.apply_smul_sub ⟨x,hx⟩
      rw [e] at t
      change S ((-z) • x - ((-z) • x - y)) = x at t
      rwa [sub_sub_cancel] at t
    · rintro rfl
      exact ⟨r.mem_domain y,eq_sub_iff_add_eq.mpr
        ((add_comm _ _).trans (sub_eq_iff_eq_add.mp (r.smul_sub_apply y)).symm)⟩
  · intro q
    have s (y : E) := (p _ _).mp ((q (S y) y).mpr rfl)
    refine ⟨fun y => (s y).choose,fun y => ?_,fun x => ?_⟩
    · rw [(s y).choose_spec,neg_sub,sub_sub_cancel]
    · apply (q _ _).mp
      rw [p,sub_right_comm,sub_self,zero_sub,neg_neg]
      exact ⟨x.property,rfl⟩

theorem konno_inverse (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (r : -z ∈ B.resolventSet) {T : F →L[ℂ] F}
    (l : Function.LeftInverse T (Riesz.birman L J (R B z)))
    (u : Function.RightInverse T (Riesz.birman L J (R B z))) :
    A.IsResolventAt (-z) (Riesz.konno L J (R B z) T) := by
  have e := (graph_criterion (S := R B z) p).mp (LinearPMap.isResolventAt_resolvent r)
  apply (graph_criterion q).mpr
  intro x y
  rw [Riesz.shifted,sub_right_comm,e,Riesz.solution L J _ T l u]

theorem birman_resolvent (p : Realizes G B) (q : Realizes (Riesz.shifted G L J) A)
    (r : -z ∈ B.resolventSet) (hQ : IsUnit (Riesz.birman L J (R B z))) :
    -z ∈ A.resolventSet := by
  obtain ⟨T,l,u⟩ := isUnit_iff_exists.mp hQ
  exact (konno_inverse p q r (T := T)
    (fun x => DFunLike.congr_fun u x) (fun x => DFunLike.congr_fun l x)).mem_resolventSet

end Toda.Well
