import MajorVector
import TraceBound
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {X : Type} {T : H →L[ℂ] H} {r s : ℝ}
open InnerProductSpace
variable [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

namespace Pair
variable [TopologicalSpace X] [T2Space X] [OpensMeasurableSpace X]
  [Measure.InnerRegularCompactLTTop μ] {F : Pair μ H}

theorem vacuum (hg : F.positive) (hc : Continuous (fun w : X × X => F.k w.1 w.2))
    {a : ℝ} (ha : 0 < a) :
    ∃ ρ : ℝ, 0 < ρ ∧ spectralRadius ℂ F.op = ENNReal.ofReal ρ ∧
      Module.End.HasEigenvalue F.op.toLinearMap (ρ:ℂ) ∧
      ∀ z ∈ spectrum ℂ F.op, z ≠ 0 → -Real.log ρ / a ≤ (-Complex.log z / (a:ℂ)).re := by
  obtain ⟨S,_,hS,hμ⟩ := MeasurableSet.univ.exists_lt_isCompact_of_ne_top
    (measure_ne_top μ _) (show 0 < μ Set.univ by simp)
  have hne := nonempty_of_measure_ne_zero hμ.ne'
  obtain ⟨p,_,hmin⟩ := (hS.prod hS).exists_isMinOn (hne.prod hne) hc.continuousOn
  have h₀ : 0 < F.k p.1 p.2 := (hg p.1 p.2).2
  have : Nontrivial H := ⟨0,F.u p.2,by
    intro he
    simp [k,← he] at h₀⟩
  obtain ⟨z,hz,hr⟩ := spectrum.exists_nnnorm_eq_spectralRadius F.op
  have rad : spectralRadius ℂ F.op = ENNReal.ofReal ‖z‖ := by
    rw [← hr,ENNReal.coe_nnreal_eq,coe_nnnorm]
  have hn := radius_pos hg rad (norm_nonneg _) hS.measurableSet
    (ENNReal.toReal_pos hμ.ne' (measure_ne_top μ S)) h₀
    (fun b hb c hc' => hmin (a := (b,c)) ⟨hb,hc'⟩)
  refine ⟨_,hn,rad,spectral_eigen hg hz hn rad,fun w hw hw' => ?_⟩
  have hb : ‖w‖ ≤ ‖z‖ := by
    by_contra! h
    apply spectrum.mem_iff.mp hw
    apply spectrum.mem_resolventSet_of_spectralRadius_lt
    rw [rad,ENNReal.coe_nnreal_eq,coe_nnnorm]
    exact (ENNReal.ofReal_lt_ofReal_iff (norm_pos_iff.mpr hw')).mpr h
  rw [Complex.div_ofReal_re, Complex.neg_re, Complex.log_re]
  exact div_le_div_of_nonneg_right
    (neg_le_neg (Real.log_le_log (norm_pos_iff.mpr hw') hb)) ha.le

end Pair
end Toda.Transfer
