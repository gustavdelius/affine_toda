import Transfer
import Mathlib.LinearAlgebra.Eigenspace.Basic

open ContinuousLinearMap
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  (T : H →L[ℂ] H) (θ : H → H)
  (hi : Function.Involutive θ) (hs : ∀ x y, θ (x-y) = θ x - θ y)
  (ha : ∀ (z : ℂ) x, θ (z • x) = conj z • θ x)
  (hc : ∀ x, θ (T x) = T (θ x))

include hi hs ha hc

theorem conjugate_spectrum (z : ℂ) : z ∈ spectrum ℂ T ↔ conj z ∈ spectrum ℂ T := by
  let F := fun w : ℂ => algebraMap ℂ (H →L[ℂ] H) w - T
  have h (w : ℂ) : Function.Bijective (F w) → Function.Bijective (F (conj w)) := by
    intro hw
    have he : ⇑(F (conj w)) = θ ∘ (F w) ∘ θ := by
      funext x
      simp only [F, sub_apply, ContinuousLinearMap.algebraMap_apply, Function.comp_apply, hs, ha, hc, hi x]
    rw [he]
    exact hi.bijective.comp (hw.comp hi.bijective)
  rw [spectrum.mem_iff, spectrum.mem_iff, isUnit_iff_bijective, isUnit_iff_bijective]
  have hr := h (conj z)
  rw [starRingEnd_self_apply] at hr
  exact not_congr ⟨h z, hr⟩

omit [CompleteSpace H] in
theorem conjugate_multiplicity (z : ℂ) :
    Module.rank ℂ (Module.End.maxGenEigenspace T.toLinearMap z) =
      Module.rank ℂ (Module.End.maxGenEigenspace T.toLinearMap (conj z)) := by
  let E := fun w : ℂ => Module.End.maxGenEigenspace T.toLinearMap w
  have hz : θ 0 = 0 := by simpa using hs 0 0
  have hadd (x y : H) : θ (x+y) = θ x + θ y := by
    have he := hs (x+y) y
    rw [add_sub_cancel_right] at he
    exact (eq_sub_iff_add_eq.mp he).symm
  have h (w : ℂ) (x : H) (hx : x ∈ E w) : θ x ∈ E (conj w) := by
    obtain ⟨n,hn⟩ := (Module.End.mem_maxGenEigenspace _ _ _).mp hx
    refine (Module.End.mem_maxGenEigenspace _ _ _).mpr ⟨n, ?_⟩
    rw [Module.End.pow_apply] at hn ⊢
    change (shifted T w)^[n] x = 0 at hn
    change (shifted T (conj w))^[n] (θ x) = 0
    rw [← intertwine T θ hs ha hc, hn, hz]
  let e : E z ≃+ E (conj z) :=
    { toFun := fun x => ⟨θ x.val,h z _ x.property⟩
      invFun := fun y => ⟨θ y.val,by simpa using h (conj z) _ y.property⟩
      left_inv := fun x => Subtype.ext (hi x.val)
      right_inv := fun y => Subtype.ext (hi y.val)
      map_add' := fun x y => Subtype.ext (hadd x.val y.val) }
  exact rank_eq_of_equiv_equiv (fun a : ℂ => conj a) e Complex.conjAe.bijective
    (fun a x => Subtype.ext (ha a x.val))

end Toda.Transfer
