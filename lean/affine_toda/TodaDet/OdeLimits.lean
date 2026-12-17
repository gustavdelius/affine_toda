module

public import TodaContinuum.GreenBeam
public import TodaResolvent.PaisKernel
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! If a function and its derivative have finite limits at an end,
the derivative tends to zero there. Apply the real mean value theorem
on unit intervals to each component. -/
@[expose] public section
noncomputable section
namespace Toda.OdeDet
open Complex Filter Set MeasureTheory Topology

variable {k : ℝ} {u v f : ℝ → ℂ} {l r : ℂ}

theorem projection {L : Filter ℝ} [L.NeBot] (h : L = atBot ∨ L = atTop)
    (P : ℂ →L[ℝ] ℝ) (d : ∀ x, HasDerivAt u (v x) x)
    (a : Tendsto u L (𝓝 l)) (b : Tendsto v L (𝓝 r)) : P r = 0 := by
  have dp (x : ℝ) : HasDerivAt (P ∘ u) (P (v x)) x :=
    P.hasFDerivAt.comp_hasDerivAt x (d x)
  have c : Continuous (P ∘ u) := continuous_iff_continuousAt.mpr fun x => (dp x).continuousAt
  choose t ht e using fun x : ℝ => exists_hasDerivAt_eq_slope (P ∘ u) (P ∘ v)
    (lt_add_one x) c.continuousOn (fun y _ => dp y)
  have s : Tendsto (fun x : ℝ => x+1) L L := by
    rcases h with rfl|rfl
    · exact tendsto_atBot_add_const_right _ 1 tendsto_id
    · exact tendsto_atTop_add_const_right _ 1 tendsto_id
  have u₀ : Tendsto t L L := by
    rcases h with rfl|rfl
    · exact tendsto_atBot_mono (fun x => (ht x).2.le) s
    · exact tendsto_atTop_mono (fun x => (ht x).1.le) tendsto_id
  have p := (P.continuous.tendsto _).comp a
  have m := (p.comp s).sub p
  rw [sub_self] at m
  apply tendsto_nhds_unique (((P.continuous.tendsto _).comp b).comp u₀)
  apply m.congr'
  filter_upwards with x
  simpa only [Function.comp_apply,add_sub_cancel_left,div_one] using (e x).symm

theorem derivative_zero {L : Filter ℝ} [L.NeBot] (h : L = atBot ∨ L = atTop)
    (d : ∀ x, HasDerivAt u (v x) x)
    (a : Tendsto u L (𝓝 l)) (b : Tendsto v L (𝓝 r)) : r = 0 :=
  Complex.ext (projection h reCLM d a b) (projection h imCLM d a b)

end Toda.OdeDet
