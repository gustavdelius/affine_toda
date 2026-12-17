module

public import TodaAnalysis.Representatives
public import TodaAnalysis.Sobolev

/-! Passage from hypotheses R1 and R2 to full-line square integrability. -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open MeasureTheory Filter Topology Set

abbrev leftMeasure : Measure ℝ := volume.restrict (Iic (0:ℝ))
abbrev rightMeasure : Measure ℝ := volume.restrict (Ioi (0:ℝ))

theorem glue {f : ℝ → ℂ} (l : MemLp f 2 leftMeasure) (r : MemLp f 2 rightMeasure) :
    MemLp f 2 volume := by
  have e := l.add_measure r
  rwa [leftMeasure, rightMeasure, ← compl_Iic, Measure.restrict_add_restrict_compl measurableSet_Iic] at e

abbrev Taylor := FormalMultilinearSeries ℂ ℂ ℂ

/-- The L²-valued left family and right remainder agree with their pointwise
expressions almost everywhere for each nearby parameter. -/
structure Tails (z : ℂ) (p : ℕ) (q : ℝ → Taylor) where
  u : ℝ → ℂ → ℂ
  G : ℝ → ℂ → ℂ
  X : ℂ → ℂ
  left : ℂ → Lp ℂ 2 leftMeasure
  right : ℂ → Lp ℂ 2 rightMeasure
  expansion : ∀ x, HasFPowerSeriesAt (u x) (q x) z
  growing : ∀ x, AnalyticAt ℂ (G x) z
  factor : AnalyticAt ℂ X z
  order : analyticOrderAt X z = p
  R1 : AnalyticAt ℂ left z
  R2 : AnalyticAt ℂ right z
  represents_left : ∀ᶠ a in 𝓝[≠] z, ∀ᵐ x ∂leftMeasure, left a x = u x a
  represents_right : ∀ᶠ a in 𝓝[≠] z, ∀ᵐ x ∂rightMeasure, right a x = u x a - X a * G x a

variable {z : ℂ} {p : ℕ} {q : ℝ → Taylor}

theorem square_integrable (d : Tails z p q) {n : ℕ} (hn : n < p) :
    MemLp (fun x => (q x).coeff n) 2 volume := by
  refine glue (coefficient_mem d.R1 d.expansion d.represents_left n) ?_
  let r := fun x => d.u x - d.X • d.G x
  have ar (x : ℝ) : AnalyticAt ℂ (r x) z :=
    (d.expansion x).analyticAt.sub (d.factor.smul (d.growing x))
  let s := fun x => (ar x).choose
  have hs (x : ℝ) : HasFPowerSeriesAt (r x) (s x) z := (ar x).choose_spec
  have l := coefficient_mem d.R2 hs d.represents_right n
  have eq (x : ℝ) : (q x).coeff n = (s x).coeff n := by
    obtain ⟨g,ga,_,ge⟩ := d.factor.analyticOrderAt_eq_natCast.mp d.order
    obtain ⟨t,ht,he,_⟩ := Toda.Jordan.initial_zeros (ga.smul (d.growing x)) p
    have e := (d.expansion x).eq_formalMultilinearSeries_of_eventually ((hs x).add ht) (by
      filter_upwards [ge] with a ha
      change d.u x a = d.u x a - d.X a * d.G x a + (a-z)^p * (g a * d.G x a)
      rw [ha, smul_eq_mul, mul_assoc, sub_add_cancel])
    rw [e]
    change (s x).coeff n + t.coeff n = _
    rw [he n hn, add_zero]
  simpa only [eq] using l

end Toda.Domain
