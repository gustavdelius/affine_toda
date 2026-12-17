module

public import TodaResolvent.RegularDivide

/-! The second column at a coincident pole and zero. -/
@[expose] public section
noncomputable section
namespace Toda.Collision
open Complex Toda.Regular

def formula {h : ℕ} [NeZero h] (m : ℝ) (a b c : ZMod h) (ξ z A B D : ℂ)
    (i : ZMod h) (x : ℝ) :=
  exp (rate m c z * x) * (U m a c ξ i x + (A + B * x) * W m a c ξ i x) +
    D * exp (rate m b z * x) * W m a b ξ i x

end Toda.Collision
