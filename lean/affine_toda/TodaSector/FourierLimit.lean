module

public import TodaSector.Base
public import TodaSector.Fourier

/-! The downward vertical side gives the negatively oriented Bromwich
integral of the first moment. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology MeasureTheory Complex
open Toda.Generation (CZero lap)
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [CompleteSpace E]
  {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω c t : ℝ}

theorem vertical_limit (u : CZero G U) (g : ∀ s : ℝ, 0 < s → ‖U s‖ ≤ C * Real.exp (ω*s))
    (hc : ω < c) (ht : 0 < t) (x : E) {F : ℂ → E}
    (i : Integrable (fun y : ℝ => F (↑(-c:ℝ) + y*I)))
    (e : ∀ y : ℝ, F (↑(-c:ℝ) + y*I) = exp (-↑t * (↑(-c:ℝ) + y * I)) •
      lap U (- (↑(-c:ℝ) + y * I)) (lap U (- (↑(-c:ℝ) + y * I)) x)) :
    Tendsto (fun y => -vertical F (-c) y) atTop (𝓝 ((-2 * Real.pi * I * t : ℂ) • U t x)) := by
  have a : (∫ y : ℝ, F (↑(-c:ℝ) + y*I)) = (2 * Real.pi * t : ℂ) • U t x := by
    simp_rw [e]
    apply inversion u g hc ht
    simpa only [e] using i
  have b := ((intervalIntegral_tendsto_integral i tendsto_neg_atTop_atBot tendsto_id).const_smul I).neg
  rw [a,smul_smul,← neg_smul,
    show -(I * (2 * Real.pi * t : ℂ)) = -2 * Real.pi * I * t by ring] at b
  have r : NormedSpace.complexToReal (E := E) = inferInstanceAs (NormedSpace ℝ E) :=
    NormedSpace.restrictScalars_eq ℝ ℂ
  simpa +instances only [vertical,r,id_eq] using b

end Toda.Sector
