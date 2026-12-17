module

public import TodaSpectral.Decay
public import Mathlib.Analysis.Calculus.DSlope
public import Mathlib.MeasureTheory.Function.ConvergenceInMeasure

/-! Taylor coefficients of a family with both pointwise and L² realizations.
Point evaluation need not be a bounded functional on L². -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open Filter Topology MeasureTheory

variable {μ : Measure ℝ} {z : ℂ} {F : ℂ → Lp ℂ 2 μ} {f : ℝ → ℂ → ℂ}

/-- The representative equality on a punctured neighbourhood extends to the
centre by taking an almost everywhere converging subsequence. -/
theorem at_center (hF : ContinuousAt F z) (hf : ∀ x, ContinuousAt (f x) z)
    (e : ∀ᶠ a in 𝓝[≠] z, ∀ᵐ x ∂μ, F a x = f x a) :
    ∀ᵐ x ∂μ, F z x = f x z := by
  have h : Tendsto F (𝓝[≠] z) (𝓝 (F z)) := hF.continuousWithinAt
  have t : TendstoInMeasure μ (fun a x => f x a) (𝓝[≠] z) (F z) :=
    (tendstoInMeasure_of_tendsto_Lp h).congr' e EventuallyEq.rfl
  obtain ⟨s,hs,lim⟩ := t.exists_seq_tendsto_ae'
  filter_upwards [lim] with x hx
  exact tendsto_nhds_unique hx ((hf x).tendsto.comp (hs.mono_right nhdsWithin_le_nhds))

variable {P : FormalMultilinearSeries ℂ ℂ (Lp ℂ 2 μ)}
  {q : ℝ → FormalMultilinearSeries ℂ ℂ ℂ}

theorem representative (hF : HasFPowerSeriesAt F P z)
    (hf : ∀ x, HasFPowerSeriesAt (f x) (q x) z)
    (e : ∀ᶠ a in 𝓝[≠] z, ∀ᵐ x ∂μ, F a x = f x a) (n : ℕ) :
    ∀ᵐ x ∂μ, P.coeff n x = (q x).coeff n := by
  induction n generalizing F f P q with
  | zero =>
    have h := at_center hF.continuousAt (fun x => (hf x).continuousAt) e
    filter_upwards [h] with x hx
    simp only [FormalMultilinearSeries.coeff, hF.coeff_zero, (hf x).coeff_zero, hx]
  | succ n ih =>
    have h := at_center hF.continuousAt (fun x => (hf x).continuousAt) e
    have d : ∀ᶠ a in 𝓝[≠] z, ∀ᵐ x ∂μ, dslope F z a x = dslope (f x) z a := by
      filter_upwards [e, self_mem_nhdsWithin] with a ea ha
      have ne : a ≠ z := ha
      filter_upwards [ea, h, Lp.coeFn_sub (F a) (F z),
        Lp.coeFn_smul (a-z)⁻¹ (F a - F z)] with x ex h0 es em
      rw [dslope_of_ne _ ne, dslope_of_ne _ ne, slope_def_module, slope_def_module]
      simp only [em, Pi.smul_apply, es, Pi.sub_apply, ex, h0]
    simpa only [FormalMultilinearSeries.coeff_fslope] using
      ih hF.dslope_fslope (fun x => (hf x).dslope_fslope) d

/-- Analyticity into L² is needed only for F. The pointwise power series
may have radii that depend on x. -/
theorem coefficient_mem (hF : AnalyticAt ℂ F z)
    (hf : ∀ x, HasFPowerSeriesAt (f x) (q x) z)
    (e : ∀ᶠ a in 𝓝[≠] z, ∀ᵐ x ∂μ, F a x = f x a) (n : ℕ) :
    MemLp (fun x => (q x).coeff n) 2 μ := by
  obtain ⟨p,hp⟩ := hF
  exact (Lp.memLp (p.coeff n)).ae_eq (representative hp hf e n)

end Toda.Domain
