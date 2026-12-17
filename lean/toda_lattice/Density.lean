import Gas
open MeasureTheory ProbabilityTheory Filter Matrix
open scoped ENNReal RealInnerProductSpace MatrixOrder
set_option autoImplicit false
noncomputable section
namespace Toda.Density

variable {A B I : Type} [MeasurableSpace A] [MeasurableSpace B]

theorem lin_prod_fin {n : ℕ} (μ : Fin n → Measure A) [∀ i, SigmaFinite (μ i)]
    (f : A → ℝ≥0∞) (hf : Measurable f) :
    (∫⁻ x, ∏ i, f (x i) ∂Measure.pi μ) = ∏ i, ∫⁻ y, f y ∂μ i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [← (measurePreserving_piFinSuccAbove μ 0).symm.lintegral_comp_emb
      (MeasurableEquiv.measurableEmbedding _)]
    simp only [MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv,
      Fin.prod_univ_succ, Fin.insertNth_zero, Equiv.coe_fn_mk, Fin.cons_succ,
      Fin.zero_succAbove, cast_eq, Fin.cons_zero]
    rw [lintegral_prod_mul (g := fun a : Fin n → A => ∏ i, f (a i)) (ν := Measure.pi fun j : Fin n => μ j.succ) hf.aemeasurable (by apply Measurable.aemeasurable; fun_prop),ih]

theorem lin_prod [Fintype I] (μ : I → Measure A) [∀ i, SigmaFinite (μ i)]
    (f : A → ℝ≥0∞) (hf : Measurable f) :
    (∫⁻ x, ∏ i, f (x i) ∂Measure.pi μ) = ∏ i, ∫⁻ y, f y ∂μ i := by
  let e := (Fintype.equivFin I).symm
  rw [← (measurePreserving_piCongrLeft μ e).lintegral_comp_emb
    (MeasurableEquiv.measurableEmbedding _)]
  simp_rw [← e.prod_comp, MeasurableEquiv.coe_piCongrLeft, Equiv.piCongrLeft_apply_apply,
    lin_prod_fin _ f hf]

theorem pi_density (I : Type) [Fintype I] {μ ν : Measure A} [SigmaFinite μ] [SigmaFinite ν]
    {f : A → ℝ≥0∞} (hf : Measurable f) (h : μ = ν.withDensity f) :
    (Measure.pi fun _ : I => μ) =
      (Measure.pi fun _ : I => ν).withDensity (fun x => ∏ i, f (x i)) := by
  apply Measure.pi_eq
  intro s hs
  rw [withDensity_apply _ (MeasurableSet.univ_pi hs),Measure.restrict_pi_pi,lin_prod _ f hf]
  exact Finset.prod_congr rfl fun i _ => by rw [h,withDensity_apply _ (hs i)]

theorem map_density {μ : Measure A} {ν : Measure B} {e : A → B}
    (he : Measurable e) (c : ℝ≥0∞) (hc : μ.map e = c • ν)
    {f : A → ℝ≥0∞} {g : B → ℝ≥0∞} (hg : Measurable g) (h : ∀ x, f x = g (e x)) :
    (μ.withDensity f).map e = ν.withDensity (fun x => c * g x) := by
  ext s hs
  rw [Measure.map_apply he hs,withDensity_apply _ (he hs),withDensity_apply _ hs,
    lintegral_const_mul _ hg,← smul_eq_mul,← lintegral_smul_measure,← Measure.restrict_smul,← hc,
    setLIntegral_map hs hg he]
  simp_rw [h]

end Toda.Density
