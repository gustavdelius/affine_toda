module

public import TodaSchatten.Physical
public import TodaGeneration.Result

/-! On the Hilbert model the lifted operators still generate the weak
heat flow. Both directions of the domain characterization are preserved. -/
@[expose] public section
noncomputable section
namespace Toda.Schatten
open Filter Set Topology
open Toda.Heat (Op Potential vacuum)
open Toda.Generation (CZero solitonHeat vacuumHeat)

variable {E F : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E] [IsScalarTower ℝ ℂ E]
  [NormedAddCommGroup F] [NormedSpace ℝ F] [NormedSpace ℂ F] [IsScalarTower ℝ ℂ F]

theorem change_space (e : E ≃L[ℂ] F) {G : E → E → Prop} {U : ℝ → E →L[ℂ] E}
    (u : CZero G U) :
    CZero (fun v f => G (e.symm v) (e.symm f)) (fun t => e.conjContinuousAlgEquiv (U t)) := by
  refine ⟨by rw [u.zero,map_one],fun s t hs ht => ?_,fun x => ?_,fun v f => ?_⟩
  · rw [u.law s t hs ht,map_mul]
  · exact e.continuous.comp_continuousOn (u.strong (e.symm x))
  · rw [u.graph]
    constructor
    · intro d
      have p : HasDerivWithinAt (fun t => e (U t (e.symm v))) (e (-e.symm f)) (Ici 0) 0 :=
        (e.toContinuousLinearMap.restrictScalars ℝ).hasFDerivAt.comp_hasDerivWithinAt 0 d
      rw [map_neg,e.apply_symm_apply] at p
      exact p
    · intro d
      have p : HasDerivWithinAt (fun t => e.symm (e (U t (e.symm v)))) (e.symm (-f)) (Ici 0) 0 :=
        (e.symm.toContinuousLinearMap.restrictScalars ℝ).hasFDerivAt.comp_hasDerivWithinAt 0 d
      simpa only [map_neg,e.symm_apply_apply] using p

variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

def liftOp (A : Op h) := (physical h).conjContinuousAlgEquiv A

theorem lift_sub (A B : Op h) : liftOp (A-B) = liftOp A - liftOp B :=
  map_sub (physical h).conjContinuousAlgEquiv A B

def HilbertEvolution (W : Potential h) (U : ℝ → HilbertPlane h →L[ℂ] HilbertPlane h) :=
  CZero (fun v f : HilbertPlane h => WeakDomain.Graph W 0 (fun i => v.val i) (fun i => f.val i)) U ∧
    ContinuousOn U (Ioi 0)

theorem lift_evolution {U : ℝ → Op h} {W : Potential h} (u : Heat.Evolution W U) :
    HilbertEvolution W (fun t => liftOp (U t)) := by
  have a : CZero (Generation.relation W) U := ⟨u.zero,u.law,u.strong,u.graph⟩
  exact ⟨change_space (physical h) a,
    (physical h).conjContinuousAlgEquiv.continuous.comp_continuousOn u.cont⟩

theorem vacuum_evolution (h : ℕ) [NeZero h] (m : ℝ) :
    HilbertEvolution (vacuum h m) (fun t => liftOp (vacuumHeat h m t)) :=
  lift_evolution (Generation.vacuum_solution h m)

theorem soliton_evolution (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    HilbertEvolution (Regular.matrix m a ξ) (fun t => liftOp (solitonHeat hm ha reg t)) :=
  lift_evolution (Generation.soliton_solution hm ha reg)

end Toda.Schatten
