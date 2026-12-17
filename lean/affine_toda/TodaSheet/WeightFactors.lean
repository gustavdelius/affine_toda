module

public import TodaSheet.Weight
public import TodaResolvent.SpectralGraph

@[expose] public section
noncomputable section
namespace Toda.Weight
open Filter MeasureTheory Toda.WeakDomain Toda.CyclicLimit
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} {a : ZMod h} {m : ℝ} {ξ : ℂ}

variable [NeZero h]

set_option maxHeartbeats 800000 in
theorem factors {L : State (ZMod h) →L[ℂ] Aux m a} {B : Aux m a →L[ℂ] State (ZMod h)}
    (l : ∀ f (i : Fin h), ∀ᵐ x : ℝ, L f (x,i) = f (ZMod.finEquiv h i) x)
    (b : ∀ g i, ∀ᵐ x : ℝ, B g i x =
      ∑ j : Fin h, Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j)) :
    Isolated.Factors (fun _ i j => Physical.free h m i j) (Regular.matrix m a ξ) L B := by
  intro f i
  filter_upwards [b (L f) i,ae_all_iff.mpr (l f)] with x p q
  rw [p]
  let F := fun j => Physical.delta m a ξ i j x * f j x
  change _ = ∑ j, F j
  rw [← Equiv.sum_comp (ZMod.finEquiv h).toEquiv F]
  apply Finset.sum_congr rfl
  intro j _
  exact congrArg (fun y => Physical.delta m a ξ i (ZMod.finEquiv h j) x * y) (q j)

end Toda.Weight
