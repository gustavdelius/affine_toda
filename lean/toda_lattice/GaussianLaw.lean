import VolumeLaw
open MeasureTheory ProbabilityTheory Filter Matrix
open scoped ENNReal RealInnerProductSpace MatrixOrder NNReal
set_option autoImplicit false
noncomputable section
namespace Toda.Density

variable {E F : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] [NormedAddCommGroup F] [NormedSpace ℝ F]
  [FiniteDimensional ℝ F] [MeasurableSpace F] [BorelSpace F]

def Law (μ ρ : Measure E) (Q : E → ℝ) : Prop :=
  ∃ c : ℝ≥0, 0 < c ∧ μ = ρ.withDensity (fun x => (c : ℝ≥0∞) * bell (Q x))

omit [FiniteDimensional ℝ E] in
theorem law_map {μ ρ : Measure E} [ρ.IsAddHaarMeasure] (σ : Measure F) [σ.IsAddHaarMeasure]
    {Q : E → ℝ} {P : F → ℝ} (e : E ≃L[ℝ] F) (h : Law μ ρ Q) (hp : Measurable P)
    (he : ∀ x, Q x = P (e x)) : Law (μ.map e) σ P := by
  obtain ⟨c,hc,rfl⟩ := h
  have : (ρ.map e).IsAddHaarMeasure := e.isAddHaarMeasure_map ρ
  let d := Measure.addHaarScalarFactor (ρ.map e) σ
  have hd : 0 < d := Measure.addHaarScalarFactor_pos_of_isAddHaarMeasure _ _
  refine ⟨d*c,mul_pos hd hc,?_⟩
  have hm : ρ.map e = (d:ℝ≥0∞) • σ := Measure.isAddLeftInvariant_eq_smul _ _
  have ha := map_density e.continuous.measurable _ hm
    (g := fun y => (c : ℝ≥0∞) * bell (P y)) (f := fun x => (c : ℝ≥0∞) * bell (Q x))
    (by unfold bell; fun_prop) (by intro x; rw [he])
  simpa only [ENNReal.coe_mul,mul_assoc] using ha

theorem energy_cont {D : Type} [Fintype D] [DecidableEq D] (A : Matrix D D ℝ) :
    Continuous (energy A) := by
  have he (x : Field D) : energy A x = ⟪toEuclideanCLM (𝕜 := ℝ) A x,x⟫ := by
    rw [EuclideanSpace.inner_eq_star_dotProduct,ofLp_toEuclideanCLM]
    simp [energy]
  simp_rw [show energy A = _ from funext he]
  fun_prop

theorem free_law {D : Type} [Fintype D] [DecidableEq D] {C A : Matrix D D ℝ}
    (hC : C.PosDef) (hi : A * C = 1) :
    Law (free C) volume (energy A) := by
  obtain ⟨e,he,hq⟩ := root_change hC hi
  rw [he]
  exact law_map volume e (standard_density D) (energy_cont A).measurable (fun x => (hq x).symm)

omit [NormedSpace ℝ E] [FiniteDimensional ℝ E] [NormedAddCommGroup E] [BorelSpace E] in
theorem law_pi (I : Type) [Fintype I] {μ ρ : Measure E} [SigmaFinite μ] [SigmaFinite ρ]
    {Q : E → ℝ} (h : Law μ ρ Q) (hq : Measurable Q) :
    Law (Measure.pi fun _ : I => μ) (Measure.pi fun _ => ρ) (fun x => ∑ i, Q (x i)) := by
  obtain ⟨c,hc,he⟩ := h
  refine ⟨c^Fintype.card I,by positivity,?_⟩
  rw [pi_density I (by unfold bell; fun_prop) he]
  simp_rw [Finset.prod_mul_distrib,bell_prod,Finset.prod_const,Finset.card_univ,ENNReal.coe_pow]

omit [NormedSpace ℝ E] [FiniteDimensional ℝ E] [NormedAddCommGroup E] [BorelSpace E] in
theorem integral_law {μ ρ : Measure E} {Q : E → ℝ} (h : Law μ ρ Q) (hq : Measurable Q) :
    ∃ c : ℝ, 0 < c ∧ ∀ f : E → ℂ, (∫ x, f x ∂μ) =
      (c:ℂ) * ∫ x, (Real.exp (-Q x/2) : ℂ) * f x ∂ρ := by
  obtain ⟨c,hc,rfl⟩ := h
  refine ⟨c,hc,fun f => ?_⟩
  rw [integral_withDensity_eq_integral_toReal_smul (f := fun x => (c:ℝ≥0∞) * bell (Q x)) (by unfold bell; fun_prop)
    (Eventually.of_forall fun x => ENNReal.mul_lt_top ENNReal.coe_lt_top ENNReal.ofReal_lt_top)]
  simp only [bell,ENNReal.toReal_mul,ENNReal.coe_toReal,ENNReal.toReal_ofReal
    (Real.exp_pos _).le,Complex.real_smul,Complex.ofReal_mul,mul_assoc,integral_const_mul]

end Toda.Density
