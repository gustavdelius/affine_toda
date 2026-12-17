module

public import Mathlib.Analysis.Complex.CauchyIntegral
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! The boundary of the rightward half-strip, with its interior on
the left. The vertical edge is traversed downwards. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

def vertical (F : ℂ → E) (x y : ℝ) := I • ∫ t : ℝ in -y..y, F (x+t*I)
def ray (F : ℂ → E) (x y : ℝ) := ∫ t : ℝ in Ioi x, F (t+y*I)
def contour (F : ℂ → E) (a c : ℝ) := ray F a (-c) - ray F a c - vertical F a c

end Toda.Sector
