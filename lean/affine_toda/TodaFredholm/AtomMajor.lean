module

public import TodaFredholm.Atom

/-! Uniform bounds for all finite sections on a nuclear-norm ball. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology MeasureTheory InnerProductSpace Toda.Det
open scoped _root_.Classical
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    [SecondCountableTopology E]

omit [SecondCountableTopology E] in
theorem section_bound (M : ℝ) :
    ∃ C : ℝ, ∀ A : E →L[ℂ] E, Summable A.singularValue → A.nuclearENorm.toReal ≤ M →
      ∀ {ι : Type} (e : HilbertBasis ι ℂ E) (s : Finset ι), ‖sectionDet A e s‖ ≤ C := by
  have g := Pais.majorant (abs_nonneg M)
  refine ⟨∑' n : ℕ, (Real.sqrt n)^n * |M|^n / n.factorial,?_⟩
  intro A h m ι e s
  obtain ⟨κ,u,v,ct,ne,q,t,r⟩ := controlled_expansion h
  let _ : TopologicalSpace κ := ⊥
  have : DiscreteTopology κ := ⟨rfl⟩
  let _ : MeasurableSpace κ := borel κ
  have : BorelSpace κ := ⟨rfl⟩
  obtain ⟨μ,fin,int⟩ := NuclearDet.atomic (fun i => mul_nonneg (norm_nonneg (u i))
    (norm_nonneg (v i))) q
  have a : μ.real Set.univ ≤ |M| := by
    have d := int (fun _ => 1) ⟨1,fun _ => norm_one.le⟩
    simp only [mul_one,integral_const,Complex.real_smul] at d
    exact (Complex.hasSum_ofReal.mp d).tsum_eq.symm.le.trans
      (r.trans (m.trans (le_abs_self _)))
  let K := fun i j => inner ℂ (direction (v i)) (Feature.proj e s (direction (u j)))
  have b (i j) : ‖K i j‖ ≤ 1 :=
    small _ _ (direction_bound _) ((Feature.proj_norm _ _ _).trans (direction_bound _))
  have k (n : ℕ) : ‖Fredholm.term μ K n‖ ≤ (Real.sqrt n)^n * |M|^n / n.factorial := by
    refine (SplitDet.term_bound zero_le_one b n).trans ?_
    rw [one_mul]
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ measureReal_nonneg a n) (by positivity)) (by positivity)
  have c := Summable.of_nonneg_of_le (fun _ => norm_nonneg _) k g
  rw [sectionDet,← compression int t e s]
  exact (norm_tsum_le_tsum_norm c).trans (c.tsum_le_tsum k g)

end Toda.Fred
