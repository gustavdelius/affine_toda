import OrderZero
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} (b : Schedule L) (R : Type) [Fintype R] [DecidableEq R]

def emptyGas (R : Type) [Fintype R] : GasData Empty R 0 :=
  ⟨Empty.elim,fun j => j.elim,Empty.elim,Fin.elim0⟩

theorem empty_step : (b.rows R).step (emptyGas R) = (b.rows R).base := by
  funext i
  let m := (b.rows R).m i
  have he : normalizedStep m (emptyGas R) = reference m R := by
    have hh : halfPotential m (emptyGas R) = 0 := by
      apply BoundedContinuousFunction.ext
      intro x
      change potential m (emptyGas R) x / 2 = 0
      simp [potential,source]
    rw [← disc_physical,← disc_zero m (emptyGas R)]
    simp only [discStep,family,hh,smul_zero]
  exact congrArg (lifted ((b.rows R).e i) ((b.rows R).p i)) he

theorem free_determined : Determined (b.rows R).base b.t := by
  refine Eventually.of_forall fun n W V u v => ?_
  rw [← test_widen (le_max_left W V) u,← test_widen (le_max_right W V) v]
  exact ⟨_,b.test_limit (sample_time b.grow (dt_pos n)) _ _⟩

theorem free_evolution :
    ∃ U : ℝ → H R →L[ℂ] H R, GridLimit (b.rows R).base b.t U ∧
      PositiveTimes (b.rows R).base b.t U ∧ Evolution U ∧
      (∀ t, 0 < t → IsCompactOperator (U t)) ∧
      ∀ t, 0 < t → ∀ W, ∀ u v : Field (Index W R),
        inner ℂ (test u) (U t (test v)) = (freeElement L t u v:ℂ) := by
  have hq : ∀ j, ‖(emptyGas R).charge j‖^2 < 4*Real.pi := fun j => j.elim
  have hd := b.free_determined R
  rw [← b.empty_step R] at hd
  obtain ⟨U,h⟩ := hd.full b.grow (fun f hf => (b.restrict f hf).select_grid (emptyGas R) hq)
  have hp := (b.rows R).positive_times (emptyGas R) hq symmetric (involution R)
    (fun _ => compatible) (b.free_compact R) (b.elements_of_grid (emptyGas R) h)
  have hc := fun t ht => b.compact_limit (emptyGas R) hp (t := t) ht
  rw [b.empty_step R] at h hp
  refine ⟨U,h,hp,h.evolution,hc,fun t ht W u v => ?_⟩
  have hs := sample_time b.grow ht
  have hv := h.strong id (sample b.t t) (fun _ => test v) _ _ tendsto_id hs tendsto_const_nhds
  exact tendsto_nhds_unique (tendsto_const_nhds.inner hv) (b.test_limit hs u v)

end Toda.Cylinder.Sine.Schedule
