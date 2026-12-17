module

public import TodaSector.Deform
public import TodaSector.FourierLimit

/-! Evaluation of the downward vertical integral in operator norm. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

variable {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω w : ℝ}
variable (p : Generation.Realizes G A) (u : Generation.CZero G U)
include p u

theorem left_exists : Left A := by
  obtain ⟨C,ω,_,g⟩ := Heat.growth u.law u.zero u.strong
  exact ⟨-ω,fun z hz => (lap_inverse p u g (z := z) (by rw [neg_re]; linarith)).1⟩

variable (s : Strip A α v) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t))
include s g

theorem vertical_operator (hw : ω < w) (h : -w < α) (ht : 0 < t) :
    Tendsto (fun y => -vertical (second A t) (-w) y) atTop
      (𝓝 ((-2 * Real.pi * I * t : ℂ) • U t)) := by
  have i := side_int (t := t) s (left_exists p u) h
  have m := ((intervalIntegral_tendsto_integral i tendsto_neg_atTop_atBot tendsto_id).const_smul I).neg
  have eq : -(I • ∫ y : ℝ, second A t (↑(-w:ℝ)+y*I)) = (-2 * Real.pi * I * t : ℂ) • U t := by
    ext1 x
    let T := ContinuousLinearMap.apply ℂ E x
    change T (-(I • ∫ y : ℝ, second A t (↑(-w:ℝ)+y*I))) = (-2 * Real.pi * I * t : ℂ) • U t x
    rw [map_neg,map_smul,← T.integral_comp_comm i]
    have j := T.integrable_comp i
    have e (y : ℝ) :
        T (second A t (↑(-w:ℝ)+y*I)) = exp (-↑t * (↑(-w:ℝ)+y*I)) •
          Generation.lap U (- (↑(-w:ℝ)+y*I)) (Generation.lap U (- (↑(-w:ℝ)+y*I)) x) := by
      let z : ℂ := ↑(-w:ℝ)+y*I
      have a := (lap_inverse (z := z) p u g (by simpa [z] using hw)).2
      change weight t z • R A z (R A z x) = _
      rw [a,a]
      rfl
    have q := vertical_limit u g hw ht x (F := fun z => T (second A t z)) j e
    exact tendsto_nhds_unique
      (((intervalIntegral_tendsto_integral j tendsto_neg_atTop_atBot tendsto_id).const_smul I).neg) q
  rw [eq] at m
  exact m

end Toda.Sector
