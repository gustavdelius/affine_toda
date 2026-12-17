import Orbit
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Topology.Algebra.Module.LinearPMap
open Filter Topology Set
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H}

def energyGraph (U : ℝ → H →L[ℂ] H) : Submodule ℂ (H × H) where
  carrier := {p | HasDerivWithinAt (fun t => U t p.1) (-p.2) (Ici 0) 0}
  zero_mem' := by simp; exact hasDerivWithinAt_const _ _ _
  add_mem' := by
    intro x y hx hy
    simpa [neg_add,Pi.add_def,add_comm] using!
      (show HasDerivWithinAt (fun t => U t x.1) (-x.2) (Ici 0) 0 from hx).add
        (show HasDerivWithinAt (fun t => U t y.1) (-y.2) (Ici 0) 0 from hy)
  smul_mem' := by
    intro c x hx
    simpa [Pi.smul_def] using!
      (show HasDerivWithinAt (fun t => U t x.1) (-x.2) (Ici 0) 0 from hx).const_smul c

def hamiltonian (U : ℝ → H →L[ℂ] H) := (energyGraph U).toLinearPMap

theorem energy_graph (U : ℝ → H →L[ℂ] H) : (hamiltonian U).graph = energyGraph U := by
  apply Submodule.toLinearPMap_graph_eq
  intro p hp he
  change HasDerivWithinAt (fun t => U t p.1) (-p.2) (Ici 0) 0 at hp
  simp only [he,map_zero] at hp
  exact neg_eq_zero.mp ((uniqueDiffWithinAt_Ici (0:ℝ)).eq_deriv _ hp
    (hasDerivWithinAt_const _ _ _))

theorem energy_iff (U : ℝ → H →L[ℂ] H) (x y : H) :
    (x,y) ∈ (hamiltonian U).graph ↔
      HasDerivWithinAt (fun t => U t x) (-y) (Ici 0) 0 := by rw [energy_graph]; rfl

theorem hamiltonian_vacuum [CompleteSpace H] [Nontrivial H]
    {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]
    (h : Evolution U) (a : Approximation R J U) :
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => (a.b 0 i).energy 1) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (w : H), w ≠ 0 → (w,E • w) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  obtain ⟨r,v,hv,ht,_,hd,hm⟩ := evolution_vacuum h a
  refine ⟨r,v,hv,ht,(energy_iff _ _ _).mpr ?_,?_⟩
  · rw [← neg_smul]
    exact hd
  · intro E w hw he
    rw [energy_iff,← neg_smul] at he
    exact hm E w hw (energy_orbit h he)

end Toda.Transfer
