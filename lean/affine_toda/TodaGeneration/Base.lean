module

public import TodaHeat.Evolution

/-! Strongly continuous semigroups with a prescribed negative generator.
Positive-time continuity in operator norm will follow from resolvent bounds. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]

structure CZero (G : E → E → Prop) (U : ℝ → E →L[ℂ] E) : Prop where
  zero : U 0 = 1
  law : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u
  strong : ∀ f, ContinuousOn (fun t => U t f) (Ici 0)
  graph : ∀ v f : E, G v f ↔
    HasDerivWithinAt (fun t => U t v) (-f) (Ici 0) 0

def lap (U : ℝ → E →L[ℂ] E) (z : ℂ) (f : E) :=
  ∫ t in Ioi (0:ℝ), Complex.exp (-z*t) • U t f

end Toda.Generation
