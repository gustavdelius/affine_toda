module

public import TodaDet.ProfileContinueBase

/-! Continue the deep negative energy identity across the physical sheet. -/
@[expose] public section
noncomputable section
namespace Toda.ExtendDet
open Filter Topology Complex Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
  (deep : ∀ᶠ t : ℝ in atTop, determinant m a ξ (-(t:ℂ)) =
    ∏ i : Particle h, Regular.X m a i.val (-(t:ℂ)))

include hm ha reg deep

theorem cleared (hz : z ∈ sheet h m) :
    determinant m a ξ z * factors m (Cyclic.pole m a) z =
      factors m (Cyclic.κ m a) z := by
  have hl : AnalyticOnNhd ℂ
      (fun w => determinant m a ξ w * factors m (Cyclic.pole m a) w) (sheet h m) :=
    fun w hw => ((exists_mesh hm ha reg).1 w hw).mul (analytic m _ w hw)
  obtain ⟨T,hT⟩ := eventually_atTop.mp (deep.and (eventually_gt_atTop (0:ℝ)))
  have pt : -(T:ℂ) ∈ sheet h m := by
    refine Set.mem_iInter.mpr fun i => ?_
    change (particleMass m i.val:ℂ)^2 - -(T:ℂ) ∈ slitPlane
    rw [← ofReal_pow,← ofReal_neg,← ofReal_sub,ofReal_mem_slitPlane]
    nlinarith [(hT T le_rfl).2]
  refine hl.eqOn_of_preconnected_of_frequently_eq (analytic m (Cyclic.κ m a))
    (connected h hm) pt ?_ hz
  have tend : Tendsto (fun t : ℝ => -(t:ℂ)) (𝓝[>] T) (𝓝[≠] (-(T:ℂ))) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨continuous_ofReal.neg.continuousWithinAt,?_⟩
    filter_upwards [self_mem_nhdsWithin] with t ht
    exact fun e => (show T < t from ht).ne' (ofReal_injective (neg_injective e))
  apply tend.frequently
  apply Eventually.frequently
  filter_upwards [self_mem_nhdsWithin,tend.eventually (off m a _)] with t ht np
  exact (cancel np _).mp (hT t (show T < t from ht).le).1

theorem identity (hz : z ∈ sheet h m)
    (np : ∀ i : Particle h, Regular.rate m i.val z ≠ Cyclic.pole m a i.val) :
    determinant m a ξ z = ∏ i : Particle h, Regular.X m a i.val z :=
  (cancel np _).mpr (cleared hm ha reg deep hz)

theorem germ (hz : z ∈ sheet h m) :
    ∀ᶠ w in 𝓝[≠] z, determinant m a ξ w = ∏ i : Particle h, Regular.X m a i.val w := by
  filter_upwards [mem_nhdsWithin_of_mem_nhds ((sheet_open h m).mem_nhds hz),off m a z]
    with w hw np
  exact identity hm ha reg deep hw np

end Toda.ExtendDet
