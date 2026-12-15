module

public import TodaNet.PairOrder
public import TodaContinuum.Limit
public import Mathlib.Analysis.Complex.Convex
public import Mathlib.Analysis.Convex.PathConnected
public import Mathlib.Analysis.Analytic.IsolatedZeros

/-! Geometry of the physical sheet and the finite products used to clear denominators. -/
@[expose] public section
noncomputable section
namespace Toda.ExtendDet
open Filter Topology Complex Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

theorem connected (h : ℕ) [NeZero h] (hm : 0 < m) : IsPreconnected (sheet h m) := by
  have zero : (0:ℂ) ∈ sheet h m := by
    refine Set.mem_iInter.mpr fun i => ?_
    change (particleMass m i.val:ℂ)^2 - 0 ∈ slitPlane
    rw [sub_zero,← ofReal_pow,ofReal_mem_slitPlane]
    exact pow_pos (particle_positive i.property hm) 2
  have star : StarConvex ℝ (0:ℂ) (sheet h m) := by
    intro y hy r s hr hs e
    refine Set.mem_iInter.mpr fun i => ?_
    have p := starConvex_ofReal_slitPlane (pow_pos (particle_positive i.property hm) 2)
    rw [ofReal_pow] at p
    have q := p (Set.mem_iInter.mp hy i) hr hs e
    change (particleMass m i.val:ℂ)^2 - (r • (0:ℂ) + s • y) ∈ slitPlane
    rw [show (particleMass m i.val:ℂ)^2 - (r • (0:ℂ) + s • y) =
        r • (particleMass m i.val:ℂ)^2 + s • ((particleMass m i.val:ℂ)^2 - y) by
      simp only [real_smul,show r = 1 - s from eq_sub_of_add_eq e,ofReal_sub,ofReal_one]
      ring]
    exact q
  exact (star.isPathConnected zero).isConnected.isPreconnected

theorem off (m : ℝ) (a : ZMod h) (z : ℂ) :
    ∀ᶠ w in 𝓝[≠] z, ∀ i : Particle h, Regular.rate m i.val w ≠ Cyclic.pole m a i.val := by
  refine eventually_all.mpr fun i => ?_
  by_cases e : z = ↑(particleMass m i.val ^ 2 - Cyclic.pole m a i.val ^ 2 : ℝ)
  · filter_upwards [self_mem_nhdsWithin] with w hw
    exact fun p => (show w ≠ z from hw) ((PairNet.energy_of_rate (i := i) p).trans e.symm)
  filter_upwards [eventually_ne_nhdsWithin e] with w hw
  exact fun p => hw (PairNet.energy_of_rate (i := i) p)

def factors (m : ℝ) (v : ZMod h → ℝ) (z : ℂ) :=
  ∏ i : Particle h, (Regular.rate m i.val z - v i.val)

theorem analytic (m : ℝ) (v : ZMod h → ℝ) :
    AnalyticOnNhd ℂ (factors m v) (sheet h m) :=
  Finset.analyticOnNhd_fun_prod
    (f := fun (i : Particle h) w => Regular.rate m i.val w - v i.val) Finset.univ
    fun i _ _ hw => (PairNet.analytic hw i).sub analyticAt_const

theorem cancel (np : ∀ i : Particle h, Regular.rate m i.val z ≠ Cyclic.pole m a i.val) (d : ℂ) :
    d = (∏ i : Particle h, Regular.X m a i.val z) ↔
    d * factors m (Cyclic.pole m a) z = factors m (Cyclic.κ m a) z := by
  have hn : factors m (Cyclic.pole m a) z ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun i _ => sub_ne_zero.mpr (np i)
  rw [← eq_div_iff hn]
  unfold Regular.X factors
  rw [Finset.prod_div_distrib]

end Toda.ExtendDet
