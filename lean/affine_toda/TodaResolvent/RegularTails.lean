module

public import TodaResolvent.RegularFamily

/-! Representatives of the two analytic half-line maps at every nearby
energy, including the center. Evaluation on L² is only used almost everywhere. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole gap_positive signTest energy)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

theorem representatives {p : ℕ} (d : Data m a b ξ z p) :
    ∀ᶠ w in 𝓝 z, ∀ i,
      (∀ᵐ x ∂leftMeasure, (d.tails i).left w x = incoming m a b ξ w i x) ∧
      (∀ᵐ x ∂rightMeasure, (d.tails i).right w x =
        incoming m a b ξ w i x - X m a b w * d.grow w i x) := by
  rw [eventually_all]
  intro i
  let t := d.tails i
  have l := t.represents_left
  have r := t.represents_right
  have a (x) := (t.expansion x).analyticAt.continuousAt
  have b (x) := (a x).sub (t.factor.continuousAt.mul (t.growing x).continuousAt)
  have cl := at_center t.R1.continuousAt a l
  have cr := at_center t.R2.continuousAt b r
  rw [eventually_nhdsWithin_iff] at l r
  filter_upwards [l,r] with w u v
  simp only [← d.exactWave,← d.exactGrow,← d.common i]
  by_cases hw : w = z
  · subst w
    exact ⟨cl,cr⟩
  exact ⟨u hw,v hw⟩

end Toda.Regular
