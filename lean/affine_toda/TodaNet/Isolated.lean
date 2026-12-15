module

public import TodaNet.Count
public import TodaNet.Ray

/-! The isolated net count on the sum-zero weak Schrödinger graph.
The only background assumptions are the cyclic soliton parameters
and nonvanishing of its tau functions on the real axis. -/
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

theorem spectral (e : eigenvalue m a ξ z) : z ∈ spectrum m a ξ := by
  obtain ⟨u,hu,g⟩ := e
  intro inv
  obtain ⟨_,_,t⟩ := resolvent_bound inv
  have h := t u 0 g
  rw [norm_zero,mul_zero] at h
  exact hu (norm_le_zero_iff.mp h)

theorem isolated_net_count (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (s : isolated m a ξ z) :
    (span ℂ (roots m a ξ z) : Set _) = roots m a ξ z ∧
    FiniteDimensional ℂ (span ℂ (roots m a ξ z)) ∧
    roots m a ξ z = {u | Modal.restricted (matrix m a ξ) z u 0} ∧
    (multiplicity m a ξ z : WithTop ℤ) =
      ∑ i : Particle h, meromorphicOrderAt (X m a i.val) z ∧
    (multiplicity m a ξ z : WithTop ℤ) =
      meromorphicOrderAt (fun w => ∏ i : Particle h, X m a i.val w) z := by
  have hs := off_ray hm ha reg s
  obtain ⟨r,fd,_,g,_⟩ := classification hm ha reg hs
  exact ⟨r,fd,g,(net_count hm ha reg hs).2⟩

end Toda.Net
