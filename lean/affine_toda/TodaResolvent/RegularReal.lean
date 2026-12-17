module

public import TodaResolvent.RegularChannels
public import TodaResolvent.RegularTails

/-! All physical closed species at a real energy. The constant cyclic
Fourier mode is omitted because its affine-root vector vanishes. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole gap_positive signTest energy)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

open Toda.Classical (particleMass)

abbrev Species (h : ℕ) (m E : ℝ) := {b : ZMod h // b ≠ 0 ∧ E < particleMass m b ^ 2}

omit [NeZero h] in
theorem real_closed {E : ℝ} (t : E < particleMass m b ^ 2) : ClosedAt m b E := by
  have p := sub_pos.mpr t
  refine ⟨Real.sqrt (particleMass m b ^ 2 - E),Real.sqrt_pos.mpr p,?_⟩
  rw [← ofReal_pow,← ofReal_pow,Real.sq_sqrt p.le,ofReal_sub,sub_sub_cancel]

theorem all_closed {E : ℝ} (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (clear : Clear m a E) :
    ∃ q, Nonempty (Spectrum.Channels (matrix m a ξ) E
      (fun i : Species h m E => order m a i.val E) q) :=
  simultaneous hm ha reg clear (fun i : Species h m E => i.val) Subtype.val_injective
    (fun i => i.property.1) (fun i => real_closed i.property.2)

end Toda.Regular
