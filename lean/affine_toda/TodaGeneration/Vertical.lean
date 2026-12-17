module

public import TodaGeneration.LapGraph
public import TodaHeat.GaussVertical
public import TodaHeat.PhaseVertical

/-! Identify the orbit integral with the physical inverse before using
the vertical bounds of the heat-trace argument. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Heat (Potential Op Resolves Evolution vacuum)
open Toda.Modal (plane)
open Toda.WeakDomain (Graph State)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}
variable {U V : ℝ → Op h} {W : Potential h}

theorem vertical_inverse (u : CZero (relation W) U)
    {C ω c : ℝ} (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hc : ω < c)
    (y : ℝ) :
    ∃ R : Op h, (∀ f, R f = lap U (Heat.line c y) f) ∧ Resolves W (-Heat.line c y) R := by
  have := Sheet.complete h
  have p : ω < (Heat.line c y).re := by rwa [Heat.line_re]
  obtain ⟨R,e,q⟩ := lap_graph u g p
  refine ⟨R,e,fun v f => ?_⟩
  rw [FreeMode.shift W _ 0,zero_sub,neg_neg]
  exact q v f

theorem lap_estimate {C ω c M : ℝ} (u : CZero (relation W) U)
    (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hc : ω < c)
    (b : ∀ y : ℝ, ∀ R : Op h, Resolves W (-Heat.line c y) R → ‖R‖ ≤ M / (1+|y|)) :
    ∀ y : ℝ, ∀ f, ‖lap U (Heat.line c y) f‖ ≤ M / (1+|y|) * ‖f‖ := by
  intro y f
  obtain ⟨R,e,p⟩ := vertical_inverse u g hc y
  rw [← e]
  exact (R.le_opNorm f).trans (mul_le_mul_of_nonneg_right (b y R p) (norm_nonneg f))

def Decay (W : Potential h) : Prop :=
  ∃ M : ℝ, ∀ᶠ c : ℝ in atTop, ∀ y : ℝ, ∀ R : Op h,
    Resolves W (-Heat.line c y) R → ‖R‖ ≤ M / (1+|y|)

theorem vacuum_decay (h : ℕ) [NeZero h] (m : ℝ) : Decay (vacuum h m) := by
  obtain ⟨M,p,b⟩ := Heat.free_vertical h m
  refine ⟨M,?_⟩
  filter_upwards [eventually_ge_atTop (1:ℝ)] with c hc
  intro y R r
  exact (b c hc y R r).trans (div_le_div_of_nonneg_left p (by positivity) (add_le_add hc le_rfl))

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem soliton_decay (v : CZero (relation (vacuum h m)) V) :
    Decay (Regular.matrix m a ξ) := by
  have := Sheet.complete h
  obtain ⟨M,p,b⟩ := Heat.free_vertical h m
  obtain ⟨C,ω,_,g⟩ := Heat.growth v.law v.zero v.strong
  refine ⟨2*M,?_⟩
  filter_upwards [Heat.vertical hm ha reg p b,eventually_gt_atTop ω] with c t hc
  intro y R r
  obtain ⟨S,_,q⟩ := vertical_inverse v g hc y
  exact t y R S r q

end Toda.Generation
