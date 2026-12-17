module

public import TodaHeat.GaussGreen
public import Mathlib.MeasureTheory.Function.AEEqOfIntegral
public import Mathlib.MeasureTheory.Integral.Prod

/-! Evaluate a Bochner integral of Green columns almost everywhere.
Test against indicators of sets of finite measure, where the uniform
pointwise bound suffices for Fubini. -/
@[expose] public section
noncomputable section
namespace Toda.Gauss
open Filter MeasureTheory Set Complex
variable {α : Type} [MeasurableSpace α] {μ : Measure α} {q : α → ℂ} {y : α → ℝ} {k : ℝ}

theorem synth_integrable (hk : 0 < k) (hy : Measurable y) (hq : Integrable q μ) :
    Integrable (fun t => q t • column k (y t)) μ := by
  obtain ⟨B,hB⟩ := column_bound hk
  exact hq.smul_bdd B ((column_cont hk).stronglyMeasurable.comp_measurable hy).aestronglyMeasurable
    (Eventually.of_forall fun t => hB (y t))

theorem green_bound (hk : 0 < k) (x y : ℝ) :
    ‖Pais.green k x y‖ ≤ 1 / ‖2*(k:ℂ)‖ := by
  rw [Pais.green,norm_div,norm_exp,mul_re,neg_re,ofReal_re,ofReal_re,ofReal_im,mul_zero,sub_zero]
  apply div_le_div_of_nonneg_right _ (norm_nonneg _)
  exact Real.exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hk.le) (abs_nonneg _))

theorem synth_prod (hk : 0 < k) (hy : Measurable y) (hq : Integrable q μ)
    {s : Set ℝ} (hs : volume s < ⊤) :
    Integrable (fun p : α × ℝ => Pais.green k p.2 (y p.1) * q p.1)
      (μ.prod (volume.restrict s)) := by
  have : IsFiniteMeasure (volume.restrict s) := isFiniteMeasure_restrict.mpr hs.ne
  have c : Continuous (fun p : ℝ × ℝ => Pais.green k p.1 p.2) := by
    unfold Pais.green
    fun_prop
  have m : Measurable (fun p : α × ℝ => (p.2,y p.1)) :=
    measurable_snd.prodMk (hy.comp measurable_fst)
  exact (hq.comp_fst (volume.restrict s)).bdd_mul (c.stronglyMeasurable.comp_measurable m).aestronglyMeasurable
    (Eventually.of_forall fun p => green_bound hk p.2 (y p.1))

theorem synthesize [IsFiniteMeasure μ] (hk : 0 < k) (hy : Measurable y) (hq : Integrable q μ) :
    ⇑(∫ t, q t • column k (y t) ∂μ) =ᵐ[volume] fun x => ∫ t, Pais.green k x (y t) * q t ∂μ := by
  apply ae_eq_of_forall_setIntegral_eq_of_sigmaFinite
  · exact fun _ _ hs => integrableOn_Lp_of_measure_ne_top _ fact_one_le_two_ennreal.elim hs.ne
  · exact fun _ _ hs => (synth_prod hk hy hq hs).integral_prod_right
  intro s ms hs
  rw [← L2.inner_indicatorConstLp_one ms hs.ne,← integral_inner (synth_integrable hk hy hq)]
  trans ∫ t, (∫ x in s, Pais.green k x (y t) * q t) ∂μ
  · apply integral_congr_ae
    filter_upwards with t
    rw [inner_smul_right,L2.inner_indicatorConstLp_one,← integral_const_mul]
    apply integral_congr_ae
    filter_upwards [ae_restrict_of_ae (column_ae hk (y t))] with x e
    rw [e,green_symm _ (y t) x,mul_comm]
  · exact integral_integral_swap (f := fun t x => Pais.green k x (y t) * q t)
      (synth_prod hk hy hq hs)

end Toda.Gauss
