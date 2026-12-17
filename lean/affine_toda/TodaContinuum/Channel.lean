module

public import TodaContinuum.Mode

/-! The shifted problem has exactly the same incoming physical waves.
We retain the wave formula, so the final basis can be identified in L². -/
@[expose] public section
noncomputable section
namespace Toda.Modal
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Matrix
open Toda.Classical (wave particleMass wave_basis_independent)
open Toda.Regular (matrix Species)
open Toda.Cyclic (single)
variable {h : ℕ} [NeZero h] {m E : ℝ} {a : ZMod h} {ξ : ℂ}

open Toda.Regular (Data X)

def lengths (m : ℝ) (a : ZMod h) (E : ℝ) (b : Species h m E) := Regular.order m a b.val E

omit [NeZero h] in
theorem simple (m : ℝ) (a : ZMod h) (E : ℝ) (b : Species h m E) : lengths m a E b ≤ 1 := by
  unfold lengths Regular.order
  split <;> decide

theorem keep (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) (b : ZMod h) (w : ℂ) :
    op (lifted m a ξ E) w (Regular.incoming m a b ξ w) =
      op (matrix m a ξ) w (Regular.incoming m a b ξ w) := by
  funext i x
  have s : ∑ j, Regular.incoming m a b ξ w j x = 0 := by
    rw [Regular.as_wave _ _ _ _ _ reg]
    exact Physical.reconstruct_sum _ x
  simp only [op,applyV,lifted,add_mul,Finset.sum_add_distrib,← Finset.mul_sum,s,mul_zero,add_zero]

theorem shift_channel {b : ZMod h} {p : ℕ} (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (d : Data m a b ξ E p) : ClassicalFamily (lifted m a ξ E) d.tails := by
  refine {d.classical with solves := ?_}
  intro i x
  filter_upwards [d.near] with w hw
  simp only [d.exactWave]
  rw [keep reg,hw.1]
  rfl

theorem channels (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (clear : Regular.Clear m a E) :
    ∃ q, ∃ d : Channels (lifted m a ξ E) E (lengths m a E) q,
      ∀ (b : Species h m E) i x w, (d.tails b i).u x w = Regular.incoming m a b.val ξ w i x := by
  let D (b : Species h m E) : Data m a b.val ξ E (lengths m a E b) :=
    Classical.choice (Regular.regular hm ha b.property.1 reg clear (Regular.real_closed b.property.2))
  refine ⟨fun i => (D i).q,{
    tails := fun i => (D i).tails
    classical := fun i => shift_channel reg (D i)
    X := fun i => X m a i.val
    common := fun i => (D i).common
    analytic := ?_
    order := ?_
    κ := fun i => Regular.rate m i.val E
    pos := fun i => (D i).pos
    e := fun i => Cyclic.channel i.val
    independent := Cyclic.independent Subtype.val_injective (fun i => i.property.1)
    incoming := ?_
    outgoing := ?_ },fun b => (D b).exactWave⟩
  · intro i
    rw [← (D i).common 0]
    exact ((D i).tails 0).factor
  · intro i
    rw [← (D i).common 0]
    exact ((D i).tails 0).order
  · intro i j
    simp only [(D i).exactWave]
    exact ((D i).near.self_of_nhds.2.2 j).1
  · intro i j
    simp only [(D i).exactGrow]
    exact ((D i).near.self_of_nhds.2.2 j).2

end Toda.Modal
