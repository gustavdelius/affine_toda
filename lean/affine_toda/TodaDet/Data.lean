module

public import TodaContinuum.Matrix
public import TodaContinuum.Channel

/-! The physical incident wave in the nonconstant Fourier coordinates.
Divide by the scalar in the reconstruction of the incident character. -/
@[expose] public section
noncomputable section
namespace Toda.ProfileDet
open Toda.CyclicLimit Toda.Modal
variable {h : ℕ} [NeZero h]

def u (m : ℝ) (a : ZMod h) (ξ z : ℂ) (b c : Particle h) (x : ℝ) :=
  mix (modes h)⁻¹ (Regular.incoming m a c.val ξ z) b.val x / Cyclic.channel c.val 0

def y (m : ℝ) (a : ZMod h) (ξ z : ℂ) (t : ℝ × Fin h) (c : Particle h) :=
  ∑ b, second h t.1 t.2 b * u m a ξ z b c t.1

def f (m : ℝ) (a : ZMod h) (ξ z : ℂ) (b c : Particle h) (x : ℝ) :=
  (Physical.density (Classical.particleMass m a) x : ℂ) *
    ∑ j, first m a ξ x b j * y m a ξ z (x,j) c

end Toda.ProfileDet
