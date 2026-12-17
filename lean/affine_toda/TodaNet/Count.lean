module

public import TodaNet.Basis
public import TodaNet.PairCount

/-! Count algebraic multiplicity directly in the weak physical graph.
This proof uses no convergence assumptions on determinants or resolvents. -/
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

def roots (m : ℝ) (a : ZMod h) (ξ z : ℂ) : Set (State (ZMod h)) :=
  {u | ∃ n, Riesz.tower (Modal.restricted (matrix m a ξ) z) n u}

def multiplicity (m : ℝ) (a : ZMod h) (ξ z : ℂ) :=
  Module.finrank ℂ (span ℂ (roots m a ξ z))

def eigenvalue (m : ℝ) (a : ZMod h) (ξ z : ℂ) :=
  ∃ u, u ≠ 0 ∧ Modal.restricted (matrix m a ξ) z u 0

theorem on_plane (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    {u | Modal.restricted (matrix m a ξ) z u 0} = {u | Graph (matrix m a ξ) z u 0} := by
  ext u
  constructor
  · exact fun h => h.2.2
  · intro g
    exact ⟨Physical.root_sum_zero hm ha reg (z := z) ⟨1,0,g,rfl⟩,zero_mem _,g⟩

theorem classification (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hs : z ∈ sheet h m) :
    (span ℂ (roots m a ξ z) : Set _) = roots m a ξ z ∧
    FiniteDimensional ℂ (span ℂ (roots m a ξ z)) ∧
    multiplicity m a ξ z = ∑ i, order m a z i ∧
    roots m a ξ z = {u | Modal.restricted (matrix m a ξ) z u 0} ∧
    (eigenvalue m a ξ z ↔ (∑ i, order m a z i) ≠ 0) := by
  obtain ⟨v,r,_,n,g,_⟩ := basis hm ha hs reg
  obtain ⟨s,fd,dim,e⟩ := SimpleNet.criterion r n g
  have eq : roots m a ξ z = rootSpace (matrix m a ξ) z := Modal.physical hm ha reg z
  unfold multiplicity
  rw [eq,on_plane hm ha reg]
  refine ⟨s,fd,dim,g,?_⟩
  have t (u) : Modal.restricted (matrix m a ξ) z u 0 ↔ Graph (matrix m a ξ) z u 0 :=
    Set.ext_iff.mp (on_plane hm ha reg) u
  simpa only [eigenvalue,t] using e

theorem net_count (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (hs : z ∈ sheet h m) :
    FiniteDimensional ℂ (span ℂ (roots m a ξ z)) ∧
    (multiplicity m a ξ z : WithTop ℤ) =
      ∑ i : Particle h, meromorphicOrderAt (X m a i.val) z ∧
    (multiplicity m a ξ z : WithTop ℤ) =
      meromorphicOrderAt (fun w => ∏ i : Particle h, X m a i.val w) z := by
  obtain ⟨_,fd,n,_⟩ := classification hm ha reg hs
  rw [n]
  exact ⟨fd,PairNet.sum_order hm ha hs,PairNet.product_order hm ha hs⟩

end Toda.Net
