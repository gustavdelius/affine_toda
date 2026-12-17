module

public import TodaGeneration.Strong
public import TodaGeneration.Vertical
public import TodaGeneration.SmoothResult
public import TodaGeneration.FreeUnique

/-! Existence and uniqueness on nonnegative times, with the exact
generator graph and positive-time continuity required by the heat trace. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Heat (Potential Op Resolves Evolution vacuum)
open Toda.Modal (plane)
open Toda.WeakDomain (Graph State)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}
variable {U V : ℝ → Op h} {W : Potential h}

theorem evolution (u : CZero (relation W) U) (d : Decay W) : Evolution W U := by
  have := Sheet.complete h
  obtain ⟨C,ω,_,g⟩ := Heat.growth u.law u.zero u.strong
  obtain ⟨M,b⟩ := d
  obtain ⟨c,r,hc⟩ := (b.and (eventually_gt_atTop ω)).exists
  exact ⟨u.zero,u.law,u.strong,norm_cont u g hc (lap_estimate u g hc r),u.graph⟩

theorem vacuum_exists (h : ℕ) [NeZero h] (m : ℝ) :
    ∃ V : ℝ → Op h, Evolution (vacuum h m) V := by
  obtain ⟨V,v⟩ := vacuum_strong h m
  exact ⟨V,evolution v (vacuum_decay h m)⟩

def vacuumHeat (h : ℕ) [NeZero h] (m : ℝ) := (vacuum_exists h m).choose

theorem vacuum_solution (h : ℕ) [NeZero h] (m : ℝ) :
    Evolution (vacuum h m) (vacuumHeat h m) := (vacuum_exists h m).choose_spec

theorem vacuum_unique (v : Evolution (vacuum h m) V) :
    EqOn V (vacuumHeat h m) (Ici 0) := unique v (vacuum_solution h m)

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem soliton_exists :
    ∃ U : ℝ → Op h, Evolution (Regular.matrix m a ξ) U := by
  obtain ⟨V,v⟩ := vacuum_strong h m
  obtain ⟨U,u⟩ := soliton_strong hm ha reg
  exact ⟨U,evolution u (soliton_decay hm ha reg v)⟩

def solitonHeat := (soliton_exists hm ha reg).choose

theorem soliton_solution :
    Evolution (Regular.matrix m a ξ) (solitonHeat hm ha reg) :=
  (soliton_exists hm ha reg).choose_spec

theorem soliton_unique (u : Evolution (Regular.matrix m a ξ) U) :
    EqOn U (solitonHeat hm ha reg) (Ici 0) := unique u (soliton_solution hm ha reg)

end Toda.Generation
