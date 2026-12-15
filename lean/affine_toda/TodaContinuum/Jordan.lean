module

public import TodaContinuum.Channel
public import TodaResolvent.RieszWeak
public import TodaContinuum.PhysicalSimple

/-! Completeness on the physical hyperplane. All intermediate weak
iterates lie in the hyperplane, and every surviving chain has length one. -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
open Toda.Classical (wave particleMass wave_basis_independent)
open Toda.Regular (matrix Species)
open Toda.Cyclic (single)
variable {h : ℕ} [NeZero h] {m E : ℝ} {a : ZMod h} {ξ : ℂ}

open Toda.WeakDomain Submodule Toda.Jordan

def plane (h : ℕ) [NeZero h] : Submodule ℂ (State (ZMod h)) where
  carrier := {u | ∑ i, u i = 0}
  zero_mem' := by simp
  add_mem' := by
    intro u v hu hv
    change ∑ i, (u i + v i) = 0
    rw [Finset.sum_add_distrib,show ∑ i, u i = 0 from hu,show ∑ i, v i = 0 from hv,add_zero]
  smul_mem' := by
    intro c u hu
    change ∑ i, c • u i = 0
    rw [← Finset.smul_sum,show ∑ i, u i = 0 from hu,smul_zero]

def restricted (V : ℝ → ZMod h → ZMod h → ℂ) (z : ℂ) (u v : State (ZMod h)) :=
  u ∈ plane h ∧ v ∈ plane h ∧ Graph V z u v

theorem physical (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (z : ℂ) :
    {u | ∃ n, Riesz.tower (restricted (matrix m a ξ) z) n u} = rootSpace (matrix m a ξ) z := by
  ext u
  have r (n : ℕ) : Riesz.tower (restricted (matrix m a ξ) z) n u ↔
      WeakDomain.tower (matrix m a ξ) z n u := by
    induction n generalizing u with
    | zero => rfl
    | succ n ih =>
      constructor
      · rintro ⟨v,⟨_,_,g⟩,t⟩
        exact ⟨v,g,(ih v).mp t⟩
      · rintro ⟨v,g,t⟩
        have hu : u ∈ rootSpace (matrix m a ξ) z := ⟨n+1,v,g,t⟩
        have hv : v ∈ rootSpace (matrix m a ξ) z := ⟨n,t⟩
        exact ⟨v,⟨Physical.root_sum_zero hm ha reg hu,Physical.root_sum_zero hm ha reg hv,g⟩,
          (ih v).mpr t⟩
  exact exists_congr r

abbrev Index (m : ℝ) (a : ZMod h) (E : ℝ) := Σ i, Fin (lengths m a E i)

theorem complete (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (clear : Regular.Clear m a E) :
    ∃ v : Index m a E → State (ZMod h),
      rootSpace (matrix m a ξ) E = (span ℂ (Set.range v) : Set _) ∧
      LinearIndependent ℂ v ∧ Module.finrank ℂ (span ℂ (Set.range v)) =
        ∑ b : Species h m E, lengths m a E b ∧
      rootSpace (matrix m a ξ) E = {u | Graph (matrix m a ξ) E u 0} ∧
      ∀ b i, v b i =ᵐ[volume] Regular.incoming m a b.1.val ξ E i := by
  obtain ⟨q,d,ex⟩ := channels hm ha reg clear
  have p := Physical.potential hm ha reg
  have col := fun j x => Physical.col_sum m a ξ x j
  have p' : Potential (lifted m a ξ E) := Physical.shift_potential p ((E:ℂ)/h)
  have bd := left_lifted hm ha E reg p'
  obtain ⟨e,li,dim⟩ := class_basis d bd
  have sr : rootSpace (matrix m a ξ) E = rootSpace (lifted m a ξ E) E :=
    Physical.shift_roots p col ((E:ℂ)/h)
  refine ⟨classVector d,sr.trans ((equivalence p').trans e),li,dim,
    Physical.shift_simple p col ((E:ℂ)/h) d bd (simple m a E),?_⟩
  intro b i
  have j : b.2.val = 0 := Nat.eq_zero_of_le_zero (Nat.le_of_lt_succ
    (lt_of_lt_of_le b.2.isLt (simple m a E b.1)))
  apply (represents (representative d b) i).trans
  refine Eventually.of_forall fun x => ?_
  change χ (q b.1) b.2.val i x = _
  rw [j,← ex]
  exact ((d.tails b.1 i).expansion x).coeff_zero 1

end Toda.Modal
