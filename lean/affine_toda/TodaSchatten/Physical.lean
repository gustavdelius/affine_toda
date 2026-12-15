module

public import TodaHeat.LaplaceTracePlane
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Topology.Algebra.Module.Equiv.Submodule

/-! The physical zero-sum space in the Hilbert direct sum of the channels.
The equivalence with the maximum-norm model leaves every component fixed. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Toda.Modal (plane)
open Toda.Heat (WaveL2)
open scoped InnerProductSpace

def zeroPlane (h : ℕ) [NeZero h] : Submodule ℂ (PiLp 2 (fun _ : ZMod h => WaveL2)) :=
  (plane h).comap (PiLp.continuousLinearEquiv 2 ℂ (fun _ : ZMod h => WaveL2)).toLinearMap

abbrev HilbertPlane (h : ℕ) [NeZero h] : Type := ↥(zeroPlane h)

instance (h : ℕ) [NeZero h] : CompleteSpace (HilbertPlane h) := by
  have c : Continuous (fun f : ZMod h → WaveL2 => ∑ i, f i) :=
    continuous_finsetSum _ fun i _ => continuous_apply i
  have t : IsClosed (plane h : Set (ZMod h → WaveL2)) := isClosed_eq c continuous_const
  have p : IsClosed (zeroPlane h : Set (PiLp 2 (fun _ : ZMod h => WaveL2))) :=
    t.preimage (PiLp.continuousLinearEquiv 2 ℂ (fun _ : ZMod h => WaveL2)).continuous
  exact p.isComplete.completeSpace_coe

def physical (h : ℕ) [NeZero h] : plane h ≃L[ℂ] HilbertPlane h :=
  ((PiLp.continuousLinearEquiv 2 ℂ (fun _ : ZMod h => WaveL2)).ofSubmodule' (plane h)).symm

variable {h : ℕ} [NeZero h]

theorem physical_apply (x : plane h) (i : ZMod h) :
    (physical h x).val i = x.val i := rfl

theorem physical_sum (x : HilbertPlane h) : ∑ i, x.val i = 0 := x.property

theorem physical_inner (x y : plane h) :
    ⟪physical h x, physical h y⟫_ℂ = ∑ i, ⟪x.val i, y.val i⟫_ℂ := rfl

theorem physical_norm_sq (x : plane h) :
    ‖physical h x‖ ^ 2 = ∑ i, ‖x.val i‖ ^ 2 :=
  PiLp.norm_sq_eq_of_L2 _ (physical h x).val

end Toda.Schatten
