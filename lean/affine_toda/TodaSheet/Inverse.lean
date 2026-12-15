module

public import TodaNet.Isolated
public import TodaResolvent.SpectralGraph
public import TodaSheet.ModeDiff

/-! Restricted Birman–Schwinger and Konno–Kuroda formulas.
The free inverse only has to invert the graph on physical sources. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.Classical (particleMass)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable {F : Type} [NormedAddCommGroup F] [NormedSpace ℂ F]
  {L : State (ZMod h) →L[ℂ] F} {B : F →L[ℂ] State (ZMod h)}
  {S : State (ZMod h) →L[ℂ] State (ZMod h)}

structure Free (m : ℝ) (a : ZMod h) (ξ z : ℂ)
    (L : State (ZMod h) →L[ℂ] F) (B : F →L[ℂ] State (ZMod h))
    (S : State (ZMod h) →L[ℂ] State (ZMod h)) : Prop where
  factor : Isolated.Factors (fun _ i j => Physical.free h m i j) (Regular.matrix m a ξ) L B
  image : ∀ r, S r ∈ plane h
  inverse : ∀ u r, r ∈ plane h → (Graph (fun _ i j => Physical.free h m i j) z u r ↔ S r = u)

variable (D : Free m a ξ z L B S)
include D

theorem Free.graph (u r : State (ZMod h)) (hr : r ∈ plane h) :
    Graph (Regular.matrix m a ξ) z u r ↔ S (r - B (L u)) = u := by
  have p : B (L u) ∈ plane h := FreeMode.delta_plane (m := m) (a := a) (ξ := ξ) (f := u) (D.factor u)
  rw [Isolated.graph z D.factor,Riesz.shifted,D.inverse u _ ((plane h).sub_mem hr p)]

theorem Free.eigen :
    Net.eigenvalue m a ξ z ↔ ∃ t, t ≠ 0 ∧ Riesz.birman L B S t = 0 := by
  constructor
  · rintro ⟨u,n,_,_,g⟩
    have e := (D.graph u 0 (zero_mem _)).mp g
    rw [zero_sub,map_neg] at e
    refine ⟨L u,fun h => n ?_,?_⟩
    · rw [h,map_zero,map_zero,neg_zero] at e
      exact e.symm
    · change L u + L (S (B (L u))) = 0
      have q := congrArg L e
      rw [map_neg] at q
      exact eq_neg_iff_add_eq_zero.mp q.symm
  · rintro ⟨t,n,e⟩
    change t + L (S (B t)) = 0 at e
    refine ⟨S (B t),fun p => n ?_,D.image _,zero_mem _,(D.graph _ 0 (zero_mem _)).mpr ?_⟩
    · rwa [p,map_zero,add_zero] at e
    rw [eq_neg_iff_add_eq_zero.mpr ((add_comm _ _).trans e),map_neg,zero_sub,neg_neg]

theorem Free.konno {T : F →L[ℂ] F}
    (l : Function.LeftInverse T (Riesz.birman L B S))
    (r : Function.RightInverse T (Riesz.birman L B S)) :
    ∃ R : plane h →L[ℂ] plane h, (∀ f : plane h, (R f).val = Riesz.konno L B S T f.val) ∧
      ∀ u f : plane h, Graph (Regular.matrix m a ξ) z u.val f.val ↔ R f = u := by
  let K := Riesz.konno L B S T
  have p (x) : K x ∈ plane h := (plane h).sub_mem (D.image x) (D.image (B (T (L (S x)))))
  let R := (K.codRestrict (plane h) p).comp (plane h).subtypeL
  refine ⟨R,fun _ => rfl,fun u f => ?_⟩
  rw [D.graph _ _ f.property,Riesz.solution L B S T l r]
  change (R f).val = u.val ↔ R f = u
  exact Subtype.val_injective.eq_iff

theorem Free.unit (hQ : IsUnit (Riesz.birman L B S)) : z ∈ Net.resolventSet m a ξ := by
  obtain ⟨T,l,r⟩ := isUnit_iff_exists.mp hQ
  have left : Function.LeftInverse T (Riesz.birman L B S) :=
    fun t => DFunLike.congr_fun r t
  have right : Function.RightInverse T (Riesz.birman L B S) :=
    fun t => DFunLike.congr_fun l t
  obtain ⟨R,_,p⟩ := D.konno left right
  exact ⟨R,p⟩

end Toda.Sheet
