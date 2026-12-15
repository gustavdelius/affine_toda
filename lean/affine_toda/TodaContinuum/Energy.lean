module

public import TodaContinuum.Jordan
public import TodaContinuum.PhysicalEnergy

/-! No negative root vectors and a single translation channel at zero.
Both statements concern the full weak H² graph. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
open Toda.Classical (wave particleMass wave_basis_independent)
open Toda.Regular (matrix Species)
open Toda.Cyclic (single)
variable {h : ℕ} [NeZero h] {m E : ℝ} {a : ZMod h} {ξ : ℂ}

open Toda.WeakDomain Submodule

theorem negative (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (he : E < 0) : rootSpace (matrix m a ξ) E = {0} := by
  obtain ⟨v,e,_⟩ := complete hm ha reg (Physical.clear_nonpos hm ha he.le)
  have empty : Set.range v = ∅ := by
    ext y
    refine ⟨?_,fun h => h.elim⟩
    rintro ⟨⟨b,k⟩,_⟩
    have t : k.val < lengths m a E b := k.isLt
    have bad : lengths m a E b = 0 := Physical.order_neg m a he b
    exact (Nat.not_lt_zero _ (lt_of_lt_of_eq t bad)).elim
  rw [e,empty,span_empty]
  rfl

theorem translation (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    ∃ u : State (ZMod h), u ≠ 0 ∧ (∀ i, u i =ᵐ[volume] Regular.incoming m a a ξ 0 i) ∧
      rootSpace (matrix m a ξ) 0 = (span ℂ {u} : Set _) ∧
      rootSpace (matrix m a ξ) 0 = {f | Graph (matrix m a ξ) 0 f 0} := by
  obtain ⟨v,e,li,_,g,w⟩ := complete hm ha reg (E := 0) (Physical.clear_nonpos hm ha le_rfl)
  let b : Species h m 0 := ⟨a,ha,pow_pos (Toda.Classical.particle_positive ha hm) 2⟩
  have l : lengths m a 0 b = 1 := by rw [lengths,Complex.ofReal_zero,Physical.order_zero hm]; simp [b]
  let i : Index m a 0 := ⟨b,0,by rw [l]; decide⟩
  have all (j : Index m a 0) : j = i := by
    obtain ⟨c,k⟩ := j
    have hc : c = b := by
      apply Subtype.ext
      change c.val = a
      by_contra ne
      have t : k.val < lengths m a 0 c := k.isLt
      have bad : lengths m a 0 c = 0 := by
        rw [lengths,Complex.ofReal_zero,Physical.order_zero hm,ite_eq_right ne]
      exact (Nat.not_lt_zero _ (lt_of_lt_of_eq t bad)).elim
    subst c
    have eq : k = i.2 := Fin.ext (Nat.eq_zero_of_le_zero
      (Nat.le_of_lt_succ (lt_of_lt_of_le k.isLt l.le)))
    exact congrArg (Sigma.mk b) eq
  refine ⟨v i,li.ne_zero i,?_,?_,?_⟩
  · simpa only [Complex.ofReal_zero] using! w i
  · have r : Set.range v = {v i} := by
      ext y
      constructor
      · rintro ⟨j,rfl⟩
        exact congrArg v (all j)
      · rintro rfl
        exact ⟨i,rfl⟩
    simpa only [Complex.ofReal_zero,r] using e
  · simpa only [Complex.ofReal_zero] using g

end Toda.Modal
