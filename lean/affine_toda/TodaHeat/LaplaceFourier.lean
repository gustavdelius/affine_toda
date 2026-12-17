module

public import TodaHeat.LaplaceTraceBase
public import Mathlib.Analysis.Fourier.Inversion

/-! Domination of partial Fourier transforms gives a continuous
relative trace at every strictly positive time. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set
open scoped FourierTransform RealInnerProductSpace Real

theorem continuous_transform {f : ℝ → ℂ} (i : Integrable f) : Continuous (𝓕 f) :=
  VectorFourier.fourierIntegral_continuous Real.continuous_fourierChar (innerSL ℝ).continuous₂ i

theorem dominated_transform {F : ℕ → ℝ → ℂ} {G : ℝ → ℂ} {B : ℝ → ℝ}
    (i : ∀ n, Integrable (F n)) (b : Integrable B) (d : ∀ n y, ‖F n y‖ ≤ B y)
    (l : ∀ y, Tendsto (fun n => F n y) atTop (𝓝 (G y))) :
    Integrable G ∧ ∀ t : ℝ, Tendsto (fun n => 𝓕 (F n) t) atTop (𝓝 (𝓕 G t)) := by
  refine ⟨b.mono' (aestronglyMeasurable_of_tendsto_ae atTop
    (fun n => (i n).1) (Eventually.of_forall l))
    (Eventually.of_forall fun y => le_of_tendsto (l y).norm (Eventually.of_forall fun n => d n y)),
    fun t => ?_⟩
  simp only [Real.fourier_eq]
  refine tendsto_integral_of_dominated_convergence B
    (fun n => ((Real.fourierIntegral_convergent_iff t).mpr (i n)).1) b (fun n => ?_) ?_
  · filter_upwards with y
    rw [Circle.norm_smul]
    exact d n y
  filter_upwards with y
  exact (l y).const_smul _

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

def dampedSquare (U : ℝ → E →L[ℂ] E) (c : ℝ) :=
  (Ioi 0).indicator (fun t => ((Real.exp (-c*t)*t^2 : ℝ) : ℂ) • U t)

variable [CompleteSpace E]

theorem fourier_functional {f : ℝ → E} (i : Integrable f) (L : E →L[ℂ] ℂ) (y : ℝ) :
    𝓕 (fun t => L (f t)) y = L (𝓕 f y) := by
  let := NormedSpace.restrictScalars ℝ ℂ E
  have m := L.integral_comp_comm ((Real.fourierIntegral_convergent_iff y).mpr i)
  simp only [Circle.smul_def,map_smul] at m
  simpa only [Real.fourier_eq,Circle.smul_def] using m

theorem fourier_trace (P : PartialTrace E) {U : ℝ → E →L[ℂ] E} {c : ℝ} {G : ℝ → ℂ}
    (u : ContinuousOn U (Ioi 0)) (i : Integrable (dampedSquare U c))
    (l : ∀ y, Tendsto (fun n => P.tr n (𝓕 (dampedSquare U c) y)) atTop (𝓝 (G y)))
    (b : ∃ B : ℝ → ℝ, Integrable B ∧ ∀ n y, ‖P.tr n (𝓕 (dampedSquare U c) y)‖ ≤ B y) :
    ∃ H : ℝ → ℂ, ContinuousOn H (Ioi 0) ∧
      (∀ t, 0 < t → Tendsto (fun n => P.tr n (U t)) atTop (𝓝 (H t))) ∧
      ∃ C : ℝ, ∀ n t, 0 < t → ‖((Real.exp (-c*t)*t^2 : ℝ) : ℂ) * P.tr n (U t)‖ ≤ C := by
  obtain ⟨B,j,d⟩ := b
  let w := fun t : ℝ => ((Real.exp (-c*t)*t^2 : ℝ) : ℂ)
  let f := fun n t => P.tr n (dampedSquare U c t)
  have a (n : ℕ) : Integrable (f n) := (P.tr n).integrable_comp i
  have e (n : ℕ) (y : ℝ) : 𝓕 (f n) y = P.tr n (𝓕 (dampedSquare U c) y) :=
    fourier_functional i _ _
  simp_rw [← e] at d l
  have k (n : ℕ) : Integrable (𝓕 (f n)) :=
    j.mono' (continuous_transform (a n)).aestronglyMeasurable (Eventually.of_forall (d n))
  obtain ⟨g,z⟩ := dominated_transform k j d l
  have cw : Continuous w := by unfold w; fun_prop
  have wn (t : ℝ) (ht : 0 < t) : w t ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (by positivity)
  have q (n : ℕ) (t : ℝ) (ht : 0 < t) : 𝓕 (𝓕 (f n)) (-t) = w t * P.tr n (U t) := by
    have h : f n =ᶠ[𝓝 t] fun y => w y * P.tr n (U y) := by
      filter_upwards [isOpen_Ioi.mem_nhds ht] with y hy
      simp only [f,dampedSquare,indicator_of_mem hy,map_smul,smul_eq_mul,w]
    have r : ContinuousAt (f n) t := (cw.continuousAt.mul
      ((P.tr n).continuous.continuousAt.comp (u.continuousAt (isOpen_Ioi.mem_nhds ht)))).congr h.symm
    rw [← Real.fourierInv_eq_fourier_neg,(a n).fourierInv_fourier_eq (k n) r]
    exact h.eq_of_nhds
  refine ⟨fun t => 𝓕 G (-t) / w t,?_,?_,∫ y, B y,?_⟩
  · exact ((continuous_transform g).comp continuous_id.neg).continuousOn.div cw.continuousOn wn
  · intro t ht
    have t' := (z (-t)).div_const (w t)
    exact t'.congr' (Eventually.of_forall fun n => by rw [q n t ht,mul_div_cancel_left₀ _ (wn _ ht)])
  intro n t ht
  change ‖w t * P.tr n (U t)‖ ≤ _
  rw [← q n t ht]
  exact (Real.norm_fourier_le_integral_norm _ _).trans
    (integral_mono (k n).norm j (d n))

end Toda.Heat
