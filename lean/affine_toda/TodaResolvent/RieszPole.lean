module

public import TodaResolvent.RieszBlock
public import Mathlib.Analysis.Meromorphic.Order

/-! The leading Laurent coefficient measures the exact nilpotence order of the spectral block. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

theorem pole_moments {n : ℕ} (m : MeromorphicAt R z)
    (o : meromorphicOrderAt R z = ((-(n:ℤ)-1 : ℤ) : WithTop ℤ)) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), (∀ x, moment R z r (n+1:ℕ) x = 0) ∧
      ∃ x, moment R z r n x ≠ 0 := by
  obtain ⟨g,ha,ne,e⟩ := (meromorphicOrderAt_eq_int_iff m).mp o
  obtain ⟨s,ps,q⟩ := Metric.mem_nhdsWithin_iff.mp e
  filter_upwards [self_mem_nhdsWithin, (gt_mem_nhds ps).filter_mono nhdsWithin_le_nhds,
    (eventually_closedBall_subset ha.eventually_analyticAt).filter_mono nhdsWithin_le_nhds]
    with r hr lt hd
  have p : 0 < r := hr
  have rel (w) (hw : w ∈ sphere z r) : w-z ≠ 0 ∧
      R w = (w-z)^(-(n:ℤ)-1) • g w := by
    have u : w ≠ z := dist_pos.mp ((mem_sphere.mp hw).symm ▸ p)
    exact ⟨sub_ne_zero.mpr u,q ⟨mem_ball.mpr ((mem_sphere.mp hw).trans_lt lt),u⟩⟩
  have d (x : E) : DifferentiableOn ℂ (fun w => g w x) (closedBall z r) := by
    intro w hw
    exact (hd hw).differentiableAt.differentiableWithinAt.clm_apply (differentiableWithinAt_const _)
  constructor
  · intro x
    have eq : Set.EqOn (fun w => (w-z)^((n+1:ℕ):ℤ) • R w x)
        (fun w => g w x) (sphere z r) := by
      intro w hw
      dsimp only
      rw [(rel w hw).2, smul_apply, smul_smul, ← zpow_add₀ (rel w hw).1,
        show ((n+1:ℕ):ℤ) + (-(n:ℤ)-1) = 0 by omega, zpow_zero, one_smul]
    rw [moment, integral_congr p.le eq, DiffContOnCl.circleIntegral_eq_zero p.le
      ((d x).mono closure_ball_subset_closedBall).diffContOnCl, smul_zero]
  · obtain ⟨x,hx⟩ : ∃ x, g z x ≠ 0 := by
      by_contra! f
      exact ne (ContinuousLinearMap.ext f)
    have eq : Set.EqOn (fun w => (w-z)^(n:ℤ) • R w x)
        (fun w => (w-z)⁻¹ • g w x) (sphere z r) := by
      intro w hw
      dsimp only
      rw [(rel w hw).2,smul_apply,smul_smul, ← zpow_add₀ (rel w hw).1,
        show (n:ℤ) + (-(n:ℤ)-1) = -1 by omega,zpow_neg_one]
    refine ⟨x,?_⟩
    rw [moment, integral_congr p.le eq, neg_smul,
      ((d x).mono closure_ball_subset_closedBall).diffContOnCl.two_pi_i_inv_smul_circleIntegral_sub_inv_smul
        (mem_ball_self p)]
    exact neg_ne_zero.mpr hx

end Toda.Riesz
