module

public import TodaFluctuation.CyclicExample
public import TodaFluctuation.FoldProfile
public import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-! Orders in the physical energy coordinate, using the same branch
of the square root as for the folded profiles. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Toda.Folded Complex
variable {h : ℕ} (m : ℝ) (a b : ZMod h)

def energyFactor (z : ℂ) := transmission m a b (-I * kappa (particleMass m b) z)

theorem energy_order (r : ℝ) (hr : 0 < r) :
    meromorphicOrderAt (energyFactor m a b) ((particleMass m b:ℂ)^2 - (r:ℂ)^2) =
      meromorphicOrderAt (transmission m a b) (-I*r) := by
  let M : ℂ := particleMass m b
  let g : ℂ → ℂ := fun z => -I * kappa M z
  have t : (M^2 - (M^2 - (r:ℂ)^2)) ∈ slitPlane := by
    rw [sub_sub_cancel, ← ofReal_pow, ofReal_mem_slitPlane]
    positivity
  have c : AnalyticAt ℂ (fun z : ℂ => M^2 - z) (M^2-(r:ℂ)^2) := analyticAt_const.sub analyticAt_id
  have ag : AnalyticAt ℂ g (M^2 - (r:ℂ)^2) :=
    analyticAt_const.mul (c.cpow analyticAt_const t)
  have dg : deriv g (M^2-(r:ℂ)^2) ≠ 0 := by
    rw [show deriv g _ = _ from ((kappa_deriv hr M).const_mul (-I)).deriv]
    exact mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (neg_ne_zero.mpr
      (inv_ne_zero (mul_ne_zero two_ne_zero (ofReal_ne_zero.mpr hr.ne'))))
  change meromorphicOrderAt (transmission m a b ∘ g) (M^2-(r:ℂ)^2) = _
  rw [meromorphicOrderAt_comp_of_deriv_ne_zero ag dg]
  simp only [g, kappa_at hr]

theorem a4_collision (hm : 0 < m) :
    meromorphicOrderAt (energyFactor m (1 : ZMod 5) 2) (↑(5/4*m^2:ℝ)) = 1 ∧
    meromorphicOrderAt (energyFactor m (1 : ZMod 5) 1) (↑(5/4*m^2:ℝ)) = -1 := by
  obtain ⟨_,hk,hp,ep⟩ := a4_growth m hm
  constructor
  · rw [← a4_energy, energy, ofReal_sub, ofReal_pow, ofReal_pow, energy_order _ _ _ _ hk]
    exact (orders m (1 : ZMod 5) 2 hm (by decide) (by decide)).1
  · rw [← ep, ofReal_sub, ofReal_pow, ofReal_pow, energy_order _ _ _ _ hp]
    exact (orders m (1 : ZMod 5) 1 hm (by decide) (by decide)).2

end Toda.Cyclic
