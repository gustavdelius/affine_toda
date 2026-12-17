module

public import TodaDet.Operator
public import TodaDet.Intrinsic

/-! The cyclic Fredholm identity in its operator form. Only the mass,
species, regularity of the background and membership of the physical
sheet are required for the continued product formula. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Toda.CyclicLimit
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}
variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem series (hz : z ∈ sheet h m) :
    letI := finite hm ha
    detOneAdd (Minor.operator (measure m a) (good hm ha reg hz)) = determinant m a ξ z := by
  have := finite hm ha
  have : Fact ((2 : ENNReal) ≠ ⊤) := ⟨ENNReal.ofNat_ne_top⟩
  exact (nuclear hm ha reg hz).det

theorem basis_limit (hz : z ∈ sheet h m) {β : Type}
    (e : HilbertBasis β ℂ (Lp ℂ 2 (measure m a))) :
    letI := finite hm ha
    Tendsto (sectionDet (Minor.operator (measure m a) (good hm ha reg hz)) e)
      atTop (𝓝 (determinant m a ξ z)) := by
  have := finite hm ha
  have : Fact ((2 : ENNReal) ≠ ⊤) := ⟨ENNReal.ofNat_ne_top⟩
  have := basis_countable e
  exact (nuclear hm ha reg hz).sections e

theorem fredholm (hz : z ∈ sheet h m)
    (np : ∀ i : Particle h, Regular.rate m i.val z ≠ Cyclic.pole m a i.val) :
    letI := finite hm ha
    detOneAdd (Minor.operator (measure m a) (good hm ha reg hz)) =
      ∏ i : Particle h, Regular.X m a i.val z :=
  (series hm ha reg hz).trans (identity hm ha reg hz np)

theorem continued (hz : z ∈ sheet h m) :
    letI := finite hm ha
    Tendsto (fun w => ∏ i : Particle h, Regular.X m a i.val w) (𝓝[≠] z)
      (𝓝 (detOneAdd (Minor.operator (measure m a) (good hm ha reg hz)))) := by
  rw [series hm ha reg hz]
  exact value hm ha reg hz

theorem sector {η : ℂ} (r : ∀ j x, Cyclic.single m a η j x ≠ 0) (hz : z ∈ sheet h m) :
    determinant m a ξ z = determinant m a η z :=
  tendsto_nhds_unique (value hm ha reg hz) (value hm ha r hz)

end Toda.Det
