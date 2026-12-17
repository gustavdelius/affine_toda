module

public import TodaNet.Sew
public import TodaNet.Modes
public import TodaNet.EdgeClass
public import TodaNet.EdgeCriterion
public import TodaContinuum.Jordan

/-! The direct physical basis, including coincident zeros and poles.
The incoming and outgoing bases are related by the collision involution. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.WeakDomain Submodule
open Toda.PairNet (order positive swap)
open Toda.SimpleNet (space)

abbrev Index (m : ℝ) (a : ZMod h) (z : ℂ) := Σ i, Fin (order m a z i)

theorem basis (hm : 0 < m) (ha : a ≠ 0) (hs : z ∈ sheet h m)
    (reg : ∀ j x, single m a ξ j x ≠ 0) :
    ∃ v : Index m a z → State (ZMod h),
      rootSpace (matrix m a ξ) z = (span ℂ (Set.range v) : Set _) ∧
      LinearIndependent ℂ v ∧ Module.finrank ℂ (span ℂ (Set.range v)) =
        ∑ i, order m a z i ∧
      rootSpace (matrix m a ξ) z = {u | Graph (matrix m a ξ) z u 0} ∧
      ∀ j i, v j i =ᵐ[volume] incoming m a j.1.val ξ z i := by
  choose d ex using put hm ha hs reg
  have left : LinearIndependent ℂ (fun i : Particle h => channel i.val) :=
    Cyclic.independent Subtype.val_injective fun i => i.property
  have right := left.comp (swap m a z) (PairNet.swap_injective hm ha hs)
  have pot := Physical.potential hm ha reg
  have col := fun j x => Physical.col_sum m a ξ x j
  have pot' : Potential (lifted m a ξ z) := Physical.shift_potential pot (z/h)
  obtain ⟨v,r,li,n,g,w⟩ := SimpleNet.class_basis d left right
    (fun i => positive hs (swap m a z i)) pot' (dimension hm ha hs reg)
  have sr : rootSpace (matrix m a ξ) z = rootSpace (lifted m a ξ z) z :=
    Physical.shift_roots pot col (z/h)
  refine ⟨v,sr.trans r,li,n,?_,?_⟩
  · ext u
    constructor
    · intro hu
      have t := Physical.root_total pot col hu
      rw [sr,g] at hu
      have q : Graph (fun x i j => matrix m a ξ x i j + z/h) z u 0 := hu
      simpa only [Set.mem_ofPred_eq,add_neg_cancel_right] using Physical.shift_graph (-(z/h)) t q
    · exact fun q => ⟨1,0,q,rfl⟩
  · intro j i
    have lo := j.2.isLt
    have hi := (d j.1).small
    have e : order m a z j.1 = 1 := Nat.le_antisymm hi (Nat.succ_le_of_lt
      ((Nat.zero_le _).trans_lt lo))
    rw [← ex j.1 e]
    exact w j i

end Toda.Net
