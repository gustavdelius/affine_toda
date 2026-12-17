module

public import TodaAnalysis.HalfLines
public import TodaProof.Operator
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.MeasureTheory.Function.LpSeminorm.Indicator

/-! A one-sided H² estimate. Average on unit intervals ending before
zero and use the fundamental theorem on the square of each function. -/
@[expose] public section
noncomputable section
namespace Toda.Control
open Toda.Domain MeasureTheory Set Filter Topology

variable {f g h : ℝ → ℂ}

private theorem moving (ch : Measurable h) (lh : MemLp h 2 volume) :
    Integrable (fun x : ℝ => ∫ t in Ioc (0:ℝ) 1, ‖h (x+t)‖^2) := by
  let K := fun p : ℝ × ℝ => ‖h (p.1+p.2)‖^2
  have ck : Measurable K :=
    (ch.comp (measurable_fst.add measurable_snd)).norm.pow_const _
  have hk : Integrable K (volume.prod (volume.restrict (Ioc (0:ℝ) 1))) := by
    apply (integrable_prod_iff' ck.aestronglyMeasurable).mpr
    constructor
    · filter_upwards with t
      exact (lh.comp_measurePreserving (measurePreserving_add_right volume t)).norm.integrable_sq
    · have e (t : ℝ) : (∫ x, ‖K (x,t)‖) = ∫ x, ‖‖h x‖^2‖ :=
        integral_add_right_eq_self (fun x => ‖‖h x‖^2‖) t
      simp_rw [e]
      exact continuous_const.integrableOn_Ioc
  exact hk.integral_prod_left

private theorem smaller (lf : MemLp f 2 leftMeasure) :
    MemLp f 2 (volume.restrict (Iic (-1:ℝ))) :=
  lf.mono_measure (Measure.restrict_mono_set _ (Iic_subset_Iic.mpr (by norm_num)))

theorem left_first (df : ∀ x, HasDerivAt f (g x) x)
    (dg : ∀ x, HasDerivAt g (h x) x) (ch : Continuous h)
    (lf : MemLp f 2 leftMeasure) (lh : MemLp h 2 leftMeasure) :
    MemLp g 2 (volume.restrict (Iic (-1:ℝ))) := by
  let μ := volume.restrict (Iic (-1:ℝ))
  let H := (Iic (0:ℝ)).indicator h
  let F := (Iic (0:ℝ)).indicator f
  have lH : MemLp H 2 volume :=
    (memLp_indicator_iff_restrict measurableSet_Iic.nullMeasurableSet).mpr lh
  have lF : MemLp F 2 volume :=
    (memLp_indicator_iff_restrict measurableSet_Iic.nullMeasurableSet).mpr lf
  have mH : Measurable H := ch.measurable.indicator measurableSet_Iic
  have cf : Continuous f := continuous_iff_continuousAt.mpr fun x => (df x).continuousAt
  have cg : Continuous g := continuous_iff_continuousAt.mpr fun x => (dg x).continuousAt
  let r := fun x : ℝ => f (x+1) - (f x + g x)
  have cr : Continuous r := by unfold r; fun_prop
  have lr : MemLp r 2 μ := by
    apply (memLp_two_iff_integrable_sq_norm cr.aestronglyMeasurable).mpr
    apply ((moving mH lH).integrableOn (s := Iic (-1:ℝ))).mono'
      (cr.norm.pow 2).aestronglyMeasurable
    filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx
    rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
    refine (step_bound df dg ch x).trans (le_of_eq ?_)
    apply setIntegral_congr_fun measurableSet_Ioc
    intro t ht
    have le : x + t ∈ Iic (0:ℝ) := by
      change x ≤ -1 at hx
      change x + t ≤ 0
      linarith [ht.2]
    simp only [H, indicator_of_mem le]
  have lt : MemLp (f ∘ (· + (1:ℝ))) 2 μ := by
    have a := lF.comp_measurePreserving (measurePreserving_add_right volume (1:ℝ))
    refine (a.restrict (Iic (-1:ℝ))).ae_eq ?_
    filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx
    have le : x + 1 ∈ Iic (0:ℝ) := by
      change x ≤ -1 at hx
      change x + 1 ≤ 0
      linarith
    exact indicator_of_mem le f
  have eq : g = (f ∘ (· + (1:ℝ)) - f) - r := by
    funext x
    simp only [Pi.sub_apply, Function.comp_apply, r]
    abel
  rw [eq]
  exact (lt.sub (smaller lf)).sub lr

theorem vanish {a : ℝ} (df : ∀ x, HasDerivAt f (g x) x)
    (lf : MemLp f 2 (volume.restrict (Iic a))) (lg : MemLp g 2 (volume.restrict (Iic a))) :
    Tendsto f atBot (𝓝 0) := by
  have sq : Tendsto (fun x => f x * f x) atBot (𝓝 0) :=
    tendsto_zero_of_hasDerivAt_of_integrableOn_Iic (a := a)
      (f' := fun x => g x * f x + f x * g x) (fun x _ => (df x).mul (df x))
      ((lg.integrable_mul lf).add (lf.integrable_mul lg)) (lf.integrable_mul lf)
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  simpa only [norm_zero, ← pow_two, norm_pow, Real.sqrt_sq (norm_nonneg _), Real.sqrt_zero]
    using sq.norm.sqrt

theorem left_decay (df : ∀ x, DifferentiableAt ℝ f x)
    (dg : ∀ x, DifferentiableAt ℝ (deriv f) x)
    (ch : Continuous (deriv (deriv f)))
    (lf : MemLp f 2 leftMeasure) (lh : MemLp (deriv (deriv f)) 2 leftMeasure) :
    Tendsto f atBot (𝓝 0) ∧ Tendsto (deriv f) atBot (𝓝 0) ∧
      ∃ C : ℝ, ∀ x ≤ (0:ℝ), ‖f x‖ ≤ C := by
  have d x := (df x).hasDerivAt
  have e x := (dg x).hasDerivAt
  have lg := left_first d e ch lf lh
  have l := vanish d (smaller lf) lg
  refine ⟨l, vanish e lg (smaller lh), ?_⟩
  obtain ⟨b,hb⟩ := eventually_atBot.mp (l.norm.eventually
    (gt_mem_nhds (show ‖(0:ℂ)‖ < 1 by simp)))
  obtain ⟨M,hM⟩ := (isCompact_Icc (a := b) (b := 0)).exists_bound_of_continuousOn
    (Differentiable.continuous df).continuousOn
  refine ⟨max 1 M, fun x hx => ?_⟩
  rcases le_total x b with h|h
  · exact le_max_of_le_left (le_of_lt (hb x h))
  exact le_max_of_le_right (hM x ⟨h,hx⟩)

open Toda.Spectrum

theorem left_mode_decay {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ}
    {z : ℂ} {f : FieldVec ι} (pot : Potential V) (hf : f ∈ twice ι)
    (hl : f ∈ square ι leftMeasure) (h : op V z f = 0) :
    (∀ i, Tendsto (f i) atBot (𝓝 0) ∧ Tendsto (deriv (f i)) atBot (𝓝 0)) ∧
      ∃ B : ℝ, 0 ≤ B ∧ ∀ x ≤ (0:ℝ), ∀ i, ‖f i x‖ ≤ B := by
  have lv (i : ι) : MemLp (applyV V f i) 2 leftMeasure := by
    refine memLp_finsetSum Finset.univ (f := fun j x => V x i j * f j x) ?_
    intro j _
    obtain ⟨C,hC⟩ := bounded (pot.cont i j) (pot.left i j).choose_spec (pot.right i j).choose_spec
    refine (hl j).of_le_mul (c := C)
      ((pot.cont i j).mul (hf j).1.continuous).aestronglyMeasurable ?_
    exact Eventually.of_forall fun x => by
      rw [norm_mul]
      exact mul_le_mul_of_nonneg_right (hC x) (norm_nonneg _)
  have lh (i : ι) : MemLp (deriv (deriv (f i))) 2 leftMeasure := by
    have eq : deriv (deriv (f i)) = applyV V f i - (fun x => z * f i x) :=
      funext fun x => (sub_eq_zero.mp (congrFun (congrFun h i) x)).symm
    rw [eq]
    exact (lv i).sub ((hl i).const_mul z)
  have d := fun i => left_decay (hf i).1 (hf i).2.1 (hf i).2.2 (hl i) (lh i)
  refine ⟨fun i => ⟨(d i).1, (d i).2.1⟩, ?_⟩
  choose C hC using fun i => (d i).2.2
  have nc (i) : 0 ≤ C i := (norm_nonneg _).trans (hC i 0 le_rfl)
  refine ⟨∑ i, C i, Finset.sum_nonneg (fun i _ => nc i), fun x hx i => ?_⟩
  exact (hC i x hx).trans (Finset.single_le_sum (f := C) (fun j _ => nc j) (Finset.mem_univ i))

end Toda.Control
