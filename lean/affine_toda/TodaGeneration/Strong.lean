module

public import TodaGeneration.GenSemigroup
public import TodaGeneration.FreePlane
public import TodaGeneration.Potential

/-! Apply the scalar estimate before adding either of the two bounded
potentials. The full cyclic generators need not be self-adjoint. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Heat (Potential Op Resolves Evolution vacuum)
open Toda.Modal (plane)
open Toda.WeakDomain (Graph State)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}
variable {U V : ℝ → Op h} {W : Potential h}

theorem sharp (h : ℕ) [NeZero h] : Sharp (relation (0 : Potential h)) := by
  intro s hs
  obtain ⟨R,r,i,d,b⟩ := laplacian h s hs
  refine ⟨R,fun v f => ?_,i,d,b⟩
  have p := r v f
  rw [FreeMode.shift _ _ 0,zero_sub,neg_neg] at p
  exact p

theorem bounded (D : Op h)
    (e : ∀ v f, relation W v f ↔ relation 0 v (f - D v)) :
    ∃ U : ℝ → Op h, CZero (relation W) U := by
  have := Sheet.complete h
  have p : relation W = fun v f => relation 0 v (f - D v) :=
    funext fun v => funext fun f => propext (e v f)
  rw [p]
  exact generate _ (sharp h) D

theorem vacuum_strong (h : ℕ) [NeZero h] (m : ℝ) :
    ∃ V : ℝ → Op h, CZero (relation (vacuum h m)) V :=
  bounded (massOp h m) (vacuum_graph m)

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem soliton_strong :
    ∃ U : ℝ → Op h, CZero (relation (Regular.matrix m a ξ)) U := by
  obtain ⟨D,e⟩ := potential_graph hm ha reg
  exact bounded D e

end Toda.Generation
