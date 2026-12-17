module

public import TodaGeneration.GenImports

/-! A single injective inverse determines the partial map on its range.
The signs here are for the generator of the heat flow. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open TauCeti.Semigroups
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

def Realizes (G : E → E → Prop) (A : E →ₗ.[ℂ] E) : Prop :=
  ∀ v f : E, G v f ↔ ∃ h : v ∈ A.domain, A ⟨v,h⟩ = -f

theorem map_of_inverse {G : E → E → Prop} {R : E →L[ℂ] E}
    (g : ∀ v f : E, G v (f - (↑(1:ℝ):ℂ) • v) ↔ R f = v)
    (i : Function.Injective R) (d : DenseRange R) :
    ∃ A : E →ₗ.[ℂ] E, Realizes G A ∧ Dense (A.domain : Set E) := by
  let W := LinearMap.range R.toLinearMap
  let e : E ≃ₗ[ℂ] W := LinearEquiv.ofInjective R.toLinearMap i
  let A : E →ₗ.[ℂ] E := ⟨W,W.subtype - e.symm.toLinearMap⟩
  have p (x : W) : R (e.symm x) = x.val :=
    congrArg Subtype.val (e.apply_symm_apply x)
  refine ⟨A,?_,d⟩
  intro v f
  have r := g v (f + v)
  rw [Complex.ofReal_one,one_smul,add_sub_cancel_right] at r
  rw [r]
  constructor
  · intro h
    have hv : v ∈ W := ⟨f+v,h⟩
    refine ⟨hv,?_⟩
    change v - e.symm ⟨v,hv⟩ = -f
    have t : e.symm ⟨v,hv⟩ = f + v := i ((p _).trans h.symm)
    rw [t]
    abel
  · rintro ⟨hv,h⟩
    change v - e.symm ⟨v,hv⟩ = -f at h
    have t : f + v = e.symm ⟨v,hv⟩ := by
      rw [← neg_neg f,← h]
      abel
    rw [t]
    exact p _

theorem Realizes.perturb {G : E → E → Prop} {A : E →ₗ.[ℂ] E}
    (g : Realizes G A) (D : E →L[ℂ] E) :
    Realizes (fun v f => G v (f - D v)) ((-D.toLinearMap) +ᵥ A) := by
  intro v f
  refine (g v (f - D v)).trans ?_
  apply exists_congr
  intro h
  change A ⟨v,h⟩ = -(f - D v) ↔ -D v + A ⟨v,h⟩ = -f
  rw [neg_add_eq_iff_eq_add,neg_sub,sub_eq_add_neg]

end Toda.Generation
