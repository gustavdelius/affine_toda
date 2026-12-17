module

public import TodaNet.Count

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

variable [NeZero h] {z : ℂ}

def rel (m : ℝ) (a : ZMod h) (ξ z : ℂ) (u r : Modal.plane h) :=
  Graph (Regular.matrix m a ξ) z u.val r.val

theorem tower_iff (m : ℝ) (a : ZMod h) (ξ z : ℂ) (n : ℕ) (u : Modal.plane h) :
    Riesz.tower (rel m a ξ z) n u ↔
      Riesz.tower (Modal.restricted (Regular.matrix m a ξ) z) n u.val := by
  induction n generalizing u with
  | zero =>
    change u = 0 ↔ u.val = 0
    exact ⟨fun e => congrArg Subtype.val e,fun e => Subtype.ext e⟩
  | succ n ih =>
    constructor
    · rintro ⟨v,g,t⟩
      exact ⟨v.val,⟨u.property,v.property,g⟩,(ih v).mp t⟩
    · rintro ⟨v,⟨_,hv,g⟩,t⟩
      exact ⟨⟨v,hv⟩,g,(ih ⟨v,hv⟩).mpr t⟩

theorem eigenspace (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hz : z ∈ CyclicLimit.sheet h m) :
    {u | ∃ n, Riesz.tower (rel m a ξ z) n u} = {u | rel m a ξ z u 0} := by
  ext u
  change (∃ n, Riesz.tower (rel m a ξ z) n u) ↔ rel m a ξ z u 0
  simp_rw [tower_iff]
  change u.val ∈ Net.roots m a ξ z ↔ _
  rw [(Net.classification hm ha reg hz).2.2.2.1]
  exact ⟨fun e => e.2.2,fun e => ⟨u.property,Submodule.zero_mem _,e⟩⟩

theorem lift_range (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hz : z ∈ CyclicLimit.sheet h m) {P : Modal.plane h →L[ℂ] Modal.plane h}
    (e : Set.range P = {u | rel m a ξ z u 0}) :
    (LinearMap.range P.toLinearMap).map (Modal.plane h).subtype =
      Submodule.span ℂ (Net.roots m a ξ z) := by
  obtain ⟨s,_,_,r,_⟩ := Net.classification hm ha reg hz
  apply SetLike.coe_injective
  rw [s,r]
  ext u
  change (∃ v : Modal.plane h, v ∈ Set.range P ∧ v.val = u) ↔
    Modal.restricted (Regular.matrix m a ξ) z u 0
  rw [e]
  constructor
  · rintro ⟨v,g,rfl⟩
    exact ⟨v.property,Submodule.zero_mem _,g⟩
  · rintro ⟨hu,_,g⟩
    exact ⟨⟨u,hu⟩,g,rfl⟩

theorem rank (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hz : z ∈ CyclicLimit.sheet h m) {P : Modal.plane h →L[ℂ] Modal.plane h}
    (t : Set.range P = {u | ∃ n, Riesz.tower (rel m a ξ z) n u}) :
    Set.range P = {u | rel m a ξ z u 0} ∧
    FiniteDimensional ℂ (LinearMap.range P.toLinearMap) ∧
    Module.finrank ℂ (LinearMap.range P.toLinearMap) = Net.multiplicity m a ξ z := by
  have e := t.trans (eigenspace hm ha reg hz)
  have q := lift_range hm ha reg hz e
  have fd := (Net.classification hm ha reg hz).2.1
  unfold Net.multiplicity
  rw [← q] at fd ⊢
  let E := Submodule.equivMapOfInjective (Modal.plane h).subtype
    (Modal.plane h).subtype_injective (LinearMap.range P.toLinearMap)
  exact ⟨e,FiniteDimensional.of_injective E.toLinearMap E.injective,E.finrank_eq⟩

end Toda.Weight
