module

public import TodaDet.Columns
public import TodaDet.SplitGauge
public import TodaDet.SplitResult

/-! Evaluate the whole-line series by the transmitted columns. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

variable (H : Inputs m a ξ z R k)
include H

theorem Inputs.channels :
    1 + Matrix.of (fun b c => ∫ t, Q m a ξ R k b t * Y m a ξ z R t c
      ∂aux h (particleMass m a)) =
    Matrix.diagonal (fun i : Particle h => Regular.X m a i.val z) := by
  ext b c
  rw [Matrix.add_apply,Matrix.one_apply,Matrix.of_apply,Matrix.diagonal_apply,(H.equations b c).2]
  split
  · subst c
    rfl
  · rfl

set_option maxHeartbeats 800000 in
theorem Inputs.factor :
    CyclicLimit.determinant m a ξ z = ∏ i : Particle h, Regular.X m a i.val z := by
  have := aux_finite h H.mass
  have := CyclicLimit.finite H.hm H.ha
  obtain ⟨B,p,b⟩ := BC.uniform (V := fun c s => Y m a ξ z R s c) H.column
  have q := Q_bound H.hm H.ha H.reg H.close
  obtain ⟨D,_,e⟩ := BC.uniform q
  unfold CyclicLimit.determinant
  rw [SplitDet.gauge (ν := aux h (particleMass m a)) (CyclicLimit.kernel m a ξ z)
    (fun s => g (particleMass m a) R s.1) (fun t => j (particleMass m a) R t.1)
    (fun s => Physical.density (particleMass m a/2) s.1)
    (by unfold Physical.density; fun_prop) (fun _ => (Physical.density_pos _ _).le)
    (weights m a) (fun s => cancel _ _ _)]
  refine (SplitDet.split_det (Y := Y m a ξ z R) (Q := Q m a ξ R k)
    Prod.fst (L_bound H.hm H.ha H.reg H.pos H.close)
    (fun c => (H.column c).cont) (fun c => (q c).cont)
    (p.trans (le_max_left B D)) (fun t c => (b c t).trans (le_max_left _ _))
    (fun c t => (e c t).trans (le_max_right _ _)) (triangular m a ξ R k) ?_).trans ?_
  · intro s t
    simp_rw [H.volterra]
    exact kernel_eq m a ξ R H.rates s t
  · rw [H.channels, Matrix.det_diagonal]

end Toda.Det
