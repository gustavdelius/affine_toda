module

public import TodaGeneration.SmoothResult
public import Mathlib.MeasureTheory.Measure.Haar.NormedSpace

/-! Fourier inversion on the left vertical line. The minus sign in the
frequency substitution comes from the choice of resolvent (A − z)⁻¹. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology MeasureTheory Set Complex
open Toda.Generation (CZero lap orbit timeWeight phase orbit_int orbit_transform
  real_fourier phase_norm)
open scoped FourierTransform RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [CompleteSpace E]
  {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω c t : ℝ}

omit [CompleteSpace E] in
theorem scale_frequency (f : ℝ → E) :
    (∫ y, f y) = (2 * Real.pi : ℂ) • ∫ y : ℝ, f (-(2 * Real.pi) * y) := by
  have p : 0 < 2 * Real.pi := by positivity
  rw [Measure.integral_comp_mul_left,abs_inv,abs_neg,abs_of_pos p,
    RCLike.real_smul_eq_coe_smul (K := ℂ),RCLike.ofReal_eq_complex_ofReal,
    ofReal_inv,ofReal_mul,ofReal_ofNat,smul_inv_smul₀ (by exact_mod_cast p.ne')]

theorem invert_scaled {f h : ℝ → E} {z : ℂ} (hz : z ≠ 0)
    (i : Integrable f) (j : Integrable h) (d : ContinuousAt h t)
    (a : ∀ y : ℝ, f (-(2 * Real.pi) * y) = z • (phase t y • 𝓕 h y)) :
    (∫ y, f y) = (2 * Real.pi : ℂ) • (z • h t) := by
  have k := i.comp_mul_left' (show -(2 * Real.pi) ≠ 0 by
    exact neg_ne_zero.mpr (by positivity))
  simp_rw [a] at k
  have k' : Integrable (fun y => phase t y • 𝓕 h y) :=
    (integrable_fun_smul_iff hz _).mp k
  have q : Integrable (𝓕 h) := by
    have m : Continuous (𝓕 h) := VectorFourier.fourierIntegral_continuous
      Real.continuous_fourierChar (innerSL ℝ).continuous₂ j
    refine k'.norm.mono' m.aestronglyMeasurable (Eventually.of_forall fun y => ?_)
    simp only [norm_smul,phase_norm,one_mul,le_refl]
  have e := j.fourierInv_fourier_eq q d
  rw [Real.fourierInv_eq_fourier_neg,real_fourier] at e
  change (∫ y : ℝ, phase t y • 𝓕 h y) = h t at e
  rw [scale_frequency f]
  simp_rw [a]
  rw [integral_smul,e]

theorem inversion (u : CZero G U) (g : ∀ s : ℝ, 0 < s → ‖U s‖ ≤ C * Real.exp (ω*s))
    (hc : ω < c) (ht : 0 < t) (x : E)
    (i : Integrable (fun y : ℝ => exp (-↑t * (↑(-c:ℝ) + y * I)) •
      lap U (- (↑(-c:ℝ) + y * I)) (lap U (- (↑(-c:ℝ) + y * I)) x))) :
    (∫ y : ℝ, exp (-↑t * (↑(-c:ℝ) + y * I)) •
      lap U (- (↑(-c:ℝ) + y * I)) (lap U (- (↑(-c:ℝ) + y * I)) x)) =
      (2 * Real.pi * t : ℂ) • U t x := by
  have cw : Continuous (timeWeight c) := by unfold timeWeight; fun_prop
  have d : orbit U c x =ᶠ[𝓝 t] fun s => timeWeight c s • U s x := by
    filter_upwards [isOpen_Ioi.mem_nhds ht] with s hs
    exact indicator_of_mem hs _
  have a : ContinuousAt (orbit U c x) t :=
    (cw.continuousAt.smul ((u.strong x).continuousAt
      (mem_of_superset (isOpen_Ioi.mem_nhds ht) Ioi_subset_Ici_self))).congr d.symm
  have b := invert_scaled (exp_ne_zero ((c:ℂ)*t)) i (orbit_int u g hc x) a
  have e : exp ((c:ℂ)*t) • orbit U c x t = (t:ℂ) • U t x := by
    rw [d.eq_of_nhds,timeWeight,smul_smul,mul_left_comm,← exp_add,neg_mul,
      add_neg_cancel,exp_zero,mul_one]
  rw [← smul_smul,← e]
  apply b
  intro y
  have l : - (↑(-c:ℝ) + ↑(-(2 * Real.pi) * y) * I) = Heat.line c y := by
    unfold Heat.line
    push_cast
    ring
  rw [orbit_transform u g hc,l,phase,smul_smul,← exp_add]
  congr 2
  push_cast
  ring

end Toda.Sector
