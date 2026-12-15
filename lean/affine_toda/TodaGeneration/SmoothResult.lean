module

public import TodaGeneration.SmoothFourier
public import TodaGeneration.SmoothBound

/-! Immediate norm continuity follows from strong continuity, an
exponential estimate and the resolvent estimate on one vertical line. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter Topology MeasureTheory Set Complex
open Toda.Laplace (ν)
open scoped FourierTransform RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedSpace ℂ E]
  [IsScalarTower ℝ ℂ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]
  {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω c M : ℝ}

omit [SMulCommClass ℂ ℝ E] in
theorem norm_cont (u : CZero G U) (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t))
    (hc : ω < c) (b : ∀ y : ℝ, ∀ f,
      ‖lap U (Heat.line c y) f‖ ≤ M / (1+|y|) * ‖f‖) :
    ContinuousOn U (Ioi 0) := by
  let F := fun x => 𝓕 (orbit U c x)
  let A := fun t => timeWeight c t • U t
  have q (x : E) (y : ℝ) : ‖F x y‖ ≤ frequencyBound M y * ‖x‖ := by
    let r := M / (1+|y|)
    have l (v : E) : ‖lap U (Heat.line c y) v‖ ≤ |r| * ‖v‖ :=
      (b y v).trans (mul_le_mul_of_nonneg_right (le_abs_self _) (norm_nonneg _))
    unfold F
    rw [orbit_transform u g hc]
    refine (l _).trans ((mul_le_mul_of_nonneg_left (l x) (abs_nonneg r)).trans (le_of_eq ?_))
    rw [← mul_assoc,← sq,sq_abs]
    rfl
  have j (x : E) : Integrable (F x) := by
    have f : Continuous (F x) := VectorFourier.fourierIntegral_continuous
      Real.continuous_fourierChar (innerSL ℝ).continuous₂ (orbit_int u g hc x)
    exact ((bound_int M).mul_const ‖x‖).mono' f.aestronglyMeasurable (Eventually.of_forall (q x))
  have cw : Continuous (timeWeight c) := by unfold timeWeight; fun_prop
  have p : ContinuousOn A (Ioi 0) := by
    refine norm_of_fourier j q ?_
    intro t ht x
    have d : orbit U c x =ᶠ[𝓝 t] fun s => timeWeight c s • U s x := by
      filter_upwards [isOpen_Ioi.mem_nhds ht] with s hs
      exact indicator_of_mem hs _
    have a : ContinuousAt (orbit U c x) t :=
      (cw.continuousAt.smul ((u.strong x).continuousAt
        (mem_of_superset (isOpen_Ioi.mem_nhds ht) Ioi_subset_Ici_self))).congr d.symm
    rw [← Real.fourierInv_eq_fourier_neg]
    exact (d.eq_of_nhds.symm.trans ((orbit_int u g hc x).fourierInv_fourier_eq (j x) a).symm)
  have ne (t : ℝ) (ht : t ∈ Ioi (0:ℝ)) : timeWeight c t ≠ 0 :=
    mul_ne_zero (ofReal_ne_zero.mpr (show 0 < t from ht).ne') (exp_ne_zero _)
  refine ((cw.continuousOn.inv₀ ne).smul p).congr ?_
  intro t ht
  exact (inv_smul_smul₀ (ne t ht) (U t)).symm

end Toda.Generation
