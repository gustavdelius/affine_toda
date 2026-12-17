module

public import TodaFredholm.FirstSchwarz
public import TodaFredholm.AtomMajor

/-! Operator norm differentiability and a local bound on the trace norm
suffice for analyticity of the determinant, even at a zero. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology

theorem analytic_limit {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℂ F]
    [CompleteSpace F] [SecondCountableTopology F] {f : ℂ → F →L[ℂ] F} {w : ℂ} {M : ℝ}
    (a : ∀ᶠ z in 𝓝 w, DifferentiableAt ℂ f z)
    (b : ∀ᶠ z in 𝓝 w, Summable (f z).singularValue ∧ (f z).nuclearENorm.toReal ≤ M) :
    AnalyticAt ℂ (fun z => Det.detOneAdd (f z)) w := by
  obtain ⟨U, sub, o, hw⟩ := mem_nhds_iff.mp (a.and b)
  have h (z : ℂ) (hz : z ∈ U) : DifferentiableAt ℂ f z ∧
      Summable (f z).singularValue ∧ (f z).nuclearENorm.toReal ≤ M := sub hz
  obtain ⟨C,c⟩ := section_bound (E := F) M
  obtain ⟨ι,e,_⟩ := exists_hilbertBasis ℂ F
  let G := fun (s : Finset ι) z => Det.sectionDet (f z) e s
  have d (s) : DifferentiableOn ℂ (G s) U := fun z hz =>
    (section_differentiable (h z hz).1 e s).differentiableWithinAt
  have r : TendstoLocallyUniformlyOn G (fun z => Det.detOneAdd (f z)) atTop U :=
    schwarz_limit o d (fun s z hz => c _ (h z hz).2.1 (h z hz).2.2 e s)
      (fun z hz => section_limit (h z hz).2.1 e)
  exact (r.differentiableOn (Eventually.of_forall d) o).analyticOnNhd o w hw

end Toda.Fred
