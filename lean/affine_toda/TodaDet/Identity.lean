module

public import TodaDet.Factor
public import TodaDet.OdeDeep
public import TodaDet.ProfileContinueOrder
public import TodaContinuum.Operator
public import TodaNet.Support

/-! Cyclic soliton Fredholm determinant on the physical sheet.
The punctured product has its actual analytic value at cancellations. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Toda.CyclicLimit
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}
variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem deep : ∀ᶠ t : ℝ in atTop, determinant m a ξ (-(t:ℂ)) =
    ∏ i : Particle h, Regular.X m a i.val (-(t:ℂ)) := by
  filter_upwards [DeepDet.deep hm ha] with t ht
  obtain ⟨R,k,r,p,b,c⟩ := ht
  exact (show Inputs m a ξ (-(t:ℂ)) R k from ⟨hm,ha,reg,r,p,b,c⟩).factor

theorem cleared (hz : z ∈ sheet h m) :
    determinant m a ξ z * ExtendDet.factors m (Cyclic.pole m a) z =
      ExtendDet.factors m (Cyclic.κ m a) z :=
  ExtendDet.cleared hm ha reg (deep hm ha reg) hz

theorem identity (hz : z ∈ sheet h m)
    (np : ∀ i : Particle h, Regular.rate m i.val z ≠ Cyclic.pole m a i.val) :
    determinant m a ξ z = ∏ i : Particle h, Regular.X m a i.val z :=
  ExtendDet.identity hm ha reg (deep hm ha reg) hz np

theorem germ (hz : z ∈ sheet h m) :
    ∀ᶠ w in 𝓝[≠] z, determinant m a ξ w = ∏ i : Particle h, Regular.X m a i.val w :=
  ExtendDet.germ hm ha reg (deep hm ha reg) hz

theorem value (hz : z ∈ sheet h m) :
    Tendsto (fun w => ∏ i : Particle h, Regular.X m a i.val w) (𝓝[≠] z)
      (𝓝 (determinant m a ξ z)) :=
  (((exists_mesh hm ha reg).1 z hz).continuousAt.continuousWithinAt :
     ContinuousWithinAt _ {z}ᶜ z).tendsto.congr' (germ hm ha reg hz)

theorem order (hz : z ∈ sheet h m) :
    analyticOrderAt (determinant m a ξ) z = Net.multiplicity m a ξ z :=
  ExtendDet.order hm ha reg (deep hm ha reg) hz

theorem vanish (hz : z ∈ sheet h m) :
    determinant m a ξ z = 0 ↔ Net.eigenvalue m a ξ z :=
  ExtendDet.vanish hm ha reg (deep hm ha reg) hz

theorem invertible (hz : z ∈ sheet h m) (e : ¬ Net.eigenvalue m a ξ z) :
    letI := finite hm ha
    IsUnit (1 + Minor.operator (measure m a) (good hm ha reg hz)) :=
  CyclicLimit.invertible hm ha reg hz (mt (vanish hm ha reg hz).mp e)

omit ha reg in
theorem a4 (r : ∀ j x, Cyclic.single m (1 : ZMod 5) ξ j x ≠ 0) :
    determinant m (1 : ZMod 5) ξ (↑(5/4*m^2:ℝ)) ≠ 0 :=
  mt (vanish hm (by decide : (1 : ZMod 5) ≠ 0) r (PairNet.a4_sheet hm)).mp
    (Net.a4_cancel hm r).1

end Toda.Det
