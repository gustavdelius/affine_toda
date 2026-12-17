module

public import TodaWell.Kink
public import TodaWell.Scalar
public import TodaChannel.Net

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Domain (applyV)
open Toda.Heat (vacuum WaveL2 Op Evolution)
open Toda.Generation (CZero vacuumHeat solitonHeat)
open Toda.Cyclic (single)
open Toda.Probe (weight root)

theorem two_action (w : ZMod 2 → ℂ) (f : ZMod 2 → ℝ → ℂ) (x : ℝ) (e : f 1 x = -f 0 x)
    (i : ZMod 2) :
    (∑ j, (∑ k, w k * root k i * root k j) * f j x) = 2 * (w 0+w 1) * f i x := by

  rcases two_cases i with rfl|rfl <;> simp [two_sum,root,e,show -(1:ZMod 2) = 1 by decide] <;> ring

theorem well_action (a : ℝ) :
    Acts (Regular.matrix (a/2) 1 shift) (fun x => a^2 + potential a x) := by
  intro f x e i
  rw [← weight_sum]
  exact two_action (fun j => weight (a/2 : ℝ) (single (a/2) 1 shift) j x) f x e i

theorem free_action (a : ℝ) : Acts (vacuum 2 (a/2)) (fun _ => a^2) := by
  intro f x e i
  simp only [applyV,vacuum,Physical.free_entry]
  rw [two_action (fun _ => (↑(a/2:ℝ) : ℂ)^2) f x e i]
  push_cast
  ring

def projectFlow (U : ℝ → Op 2) := fun t => coordinate.conjContinuousAlgEquiv (U t)

def kink (ha : 0 < a) := projectFlow
  (solitonHeat (half_pos ha) (show (1:ZMod 2) ≠ 0 by decide) (kink_regular a))

def flat (a : ℝ) := projectFlow (vacuumHeat 2 (a/2))

theorem kink_flow (ha : 0 < a) : CZero (scalarGraph (fun x => a^2 + potential a x)) (kink ha) :=
  scalar_flow (well_action a) (Generation.soliton_solution (half_pos ha)
    (show (1:ZMod 2) ≠ 0 by decide) (kink_regular a))

theorem flat_flow (a : ℝ) : CZero (scalarGraph (fun _ => a^2)) (flat a) :=
  scalar_flow (free_action a) (Generation.vacuum_solution 2 (a/2))

theorem kink_trace (ha : 0 < a) (ht : 0 < t) :
    Schatten.HasTrace (kink ha t - flat a t) ↑(Gauss.erf (a * Real.sqrt t)) := by
  have p := Generation.cyclic (half_pos ha) (show (1:ZMod 2) ≠ 0 by decide) (kink_regular a) ht
  rw [Heat.heat,← ofReal_sum,Gauss.kink,mul_div_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)] at p
  unfold kink flat projectFlow
  rw [← map_sub]
  have : Fact ((2 : ENNReal) ≠ ⊤) := ⟨by norm_num⟩
  exact (Schatten.trace_iff coordinate).mpr p

end Toda.Well
