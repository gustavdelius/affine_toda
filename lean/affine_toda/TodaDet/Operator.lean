module

public import TodaDet.Identity
public import TodaDet.Nuclear
public import TodaDet.OdeFeatureRealize
public import Mathlib.MeasureTheory.Measure.SeparableMeasure

/-! Trace-class realization for the weighted cyclic Birman–Schwinger
operator, including the normalization at removable singularities. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Toda.CyclicLimit
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}
variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem nuclear (hz : z ∈ sheet h m) :
    letI := finite hm ha
    NuclearLimit (Minor.operator (measure m a) (good hm ha reg hz)) (determinant m a ξ z) := by
  have := finite hm ha
  have : Fact ((2 : ENNReal) ≠ ⊤) := ⟨by norm_num⟩
  have : SecondCountableTopology (Lp ℂ 2 (volume : Measure ℝ)) := inferInstance
  obtain ⟨U,V,D,cu,cv,bu,bv,k⟩ := Feature.realize hm ha reg hz
  exact by_features (measure m a) (good hm ha reg hz) cu cv bu bv k

theorem operator_identity (hz : z ∈ sheet h m) (d : ℂ) :
    letI := finite hm ha
    Tendsto (fun w => ∏ i : Particle h, Regular.X m a i.val w) (𝓝[≠] z) (𝓝 d) →
    NuclearLimit (Minor.operator (measure m a) (good hm ha reg hz)) d := by
  intro t
  rw [tendsto_nhds_unique t (value hm ha reg hz)]
  exact nuclear hm ha reg hz

theorem operator_product (hz : z ∈ sheet h m)
    (np : ∀ i : Particle h, Regular.rate m i.val z ≠ Cyclic.pole m a i.val) :
    letI := finite hm ha
    NuclearLimit (Minor.operator (measure m a) (good hm ha reg hz))
      (∏ i : Particle h, Regular.X m a i.val z) := by
  rw [← identity hm ha reg hz np]
  exact nuclear hm ha reg hz

end Toda.Det
