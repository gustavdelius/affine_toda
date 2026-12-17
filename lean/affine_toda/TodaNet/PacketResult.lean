module

public import TodaNet.PacketNorm

/-! Test packets of arbitrarily large L² norm, with uniformly bounded
pointwise amplitude and uniformly bounded L² Helmholtz residual. -/
@[expose] public section
noncomputable section
namespace Toda.Packet
open Complex Filter Topology MeasureTheory Set
open scoped ContDiff

theorem packets (k : ℝ) :
    ∃ C : ℝ, ∀ L : ℝ, ∃ f : ℝ → ℂ, ContDiff ℝ 2 f ∧ HasCompactSupport f ∧
      (∀ x, ‖f x‖ ≤ 1) ∧ MemLp (deriv f) 2 volume ∧ MemLp (deriv (deriv f)) 2 volume ∧
      ∃ (h : MemLp f 2 volume) (g : MemLp (fun x => deriv (deriv f) x + (k:ℂ)^2 * f x) 2 volume),
        L ≤ ‖h.toLp f‖ ∧ ‖g.toLp _‖ ≤ C := by
  refine ⟨2 * ‖(residual_mem k).toLp _‖,fun L => ?_⟩
  let R := L^2+1
  have p : 0 ≤ R := by unfold R; positivity
  have c := window_compact k p
  have t := window_smooth k R (step_smooth k)
  have h : MemLp (window k R (step k)) 2 volume := t.continuous.memLp_of_hasCompactSupport c
  have d := (contDiff_infty_iff_deriv.mp t).2
  have e := (contDiff_infty_iff_deriv.mp d).2
  refine ⟨_,t.of_le (by simp),c,window_norm k R,d.continuous.memLp_of_hasCompactSupport c.deriv,
    e.continuous.memLp_of_hasCompactSupport c.deriv.deriv,h,?_⟩
  change ∃ g : MemLp (residual k (window k R (step k))) 2 volume,
    L ≤ ‖h.toLp _‖ ∧ ‖g.toLp _‖ ≤ _
  rw [commutes]
  obtain ⟨g,b⟩ := translate k R (residual_mem k)
  exact ⟨g,lower k L h,b⟩

end Toda.Packet
