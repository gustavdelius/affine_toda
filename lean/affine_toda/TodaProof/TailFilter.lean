module

public import TodaAnalysis.HalfLines
public import Mathlib.MeasureTheory.Function.LpSeminorm.ChebyshevMarkov
public import Mathlib.MeasureTheory.Group.Measure
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.Complex.RealDeriv

/-! L² functions tend to zero off sets of finite measure. The corresponding
left filter is invariant by every translation. Finite differences then
separate even oscillatory modes which do not converge individually. -/
@[expose] public section
noncomputable section
namespace Toda.Asymptotic
open Filter Topology MeasureTheory Complex Toda.Domain Set

abbrev far := leftMeasure.cofinite

instance far_ne : NeBot far := by
  rw [neBot_iff, Ne, ← empty_mem_iff_bot]
  simp [far, Measure.mem_cofinite, leftMeasure, Real.volume_Iic]

theorem far_le : far ≤ atBot := by
  intro s hs
  obtain ⟨A,hA⟩ := mem_atBot_sets.mp hs
  rw [far, Measure.mem_cofinite, leftMeasure, Measure.restrict_apply' measurableSet_Iic]
  have sub : sᶜ ∩ Iic (0:ℝ) ⊆ Ioc A 0 := by
    rintro x ⟨hx,ho⟩
    exact ⟨lt_of_not_ge fun h => hx (hA x h), ho⟩
  exact (measure_mono sub).trans_lt (by simp [Real.volume_Ioc])

theorem far_translate (d : ℝ) : Tendsto (fun x : ℝ => x + d) far far := by
  intro s hs
  have a : Iic (-d) ∈ far := far_le (Iic_mem_atBot _)
  have m : (fun x : ℝ => x+d) ⁻¹' s ∪ (Iic (-d))ᶜ ∈ far := by
    rw [far, Measure.mem_cofinite, leftMeasure, Measure.restrict_apply' measurableSet_Iic] at hs ⊢
    rw [← measure_preimage_add_right volume d (sᶜ ∩ Iic 0)] at hs
    refine lt_of_le_of_lt (measure_mono ?_) hs
    simp only [compl_union, compl_compl]
    rintro x ⟨⟨hx,hx'⟩,_⟩
    change x ≤ -d at hx'
    exact ⟨hx, show x + d ≤ 0 by linarith⟩
  rw [mem_map]
  filter_upwards [a,m] with x hx h
  exact Or.resolve_right h (fun h' => h' hx)

theorem tends_zero {f : ℝ → ℂ} (h : MemLp f 2 leftMeasure) :
    Tendsto f far (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  rw [far, Measure.eventually_cofinite]
  simp only [dist_zero_right, not_lt]
  have hL := (h.integrable_mul h).measure_norm_ge_lt_top (mul_pos hε hε)
  refine lt_of_le_of_lt (measure_mono ?_) hL
  intro x hx
  change ε * ε ≤ ‖f x * f x‖
  rw [norm_mul]
  exact mul_self_le_mul_self hε.le hx

theorem diff_shift (z : ℂ) (hz : z ≠ 0) :
    ∃ d : ℝ, exp (z*d) ≠ 1 := by
  by_contra! h
  have a := (((hasDerivAt_id' (0:ℝ)).ofReal_comp).const_mul z).cexp
  have b : HasDerivAt (fun x : ℝ => exp (z*x)) 0 0 := by
    rw [show (fun x : ℝ => exp (z*x)) = fun _ => 1 from funext h]
    exact hasDerivAt_const _ _
  exact hz (by simpa using a.unique b)

/-- A constant cannot be cancelled by a finite sum of nonconstant exponentials
on this filter. No choice of a common period is needed. -/
theorem separate (b : ℂ) (s : Finset ℂ) (hb : b ∉ s) (u : ℂ) (a : ℂ → ℂ)
    (h : Tendsto (fun x : ℝ => u + ∑ z ∈ s, a z * exp ((z-b)*x)) far (𝓝 0)) :
    u = 0 := by
  classical
  induction s using Finset.induction_on generalizing u a with
  | empty =>
    simp only [Finset.sum_empty, add_zero] at h
    exact tendsto_nhds_unique tendsto_const_nhds h
  | @insert j s hj ih =>
    obtain ⟨d,hd⟩ := diff_shift (j-b) (sub_ne_zero.mpr (by
      intro e
      exact hb (by simp [e])))
    let D := exp ((j-b)*d)
    let v := fun z => a z * (exp ((z-b)*d) - D)
    have t : Tendsto (fun x : ℝ => u * (1-D) + ∑ z ∈ s, v z * exp ((z-b)*x)) far (𝓝 0) := by
      have q := (h.comp (far_translate d)).sub (h.const_mul D)
      rw [mul_zero, sub_zero] at q
      apply q.congr'
      refine Eventually.of_forall fun x => ?_
      simp only [Function.comp_def, Finset.sum_insert hj, ofReal_add, mul_add, exp_add,
        Finset.mul_sum]
      have e : (∑ z ∈ s, a z * (exp ((z-b)*x) * exp ((z-b)*d))) -
          (∑ z ∈ s, D * (a z * exp ((z-b)*x))) = ∑ z ∈ s, v z * exp ((z-b)*x) := by
        rw [← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun z _ => by unfold v; ring
      rw [← e]
      unfold D
      ring
    exact (mul_eq_zero.mp (ih (fun ha => hb (Finset.mem_insert_of_mem ha)) _ _ t)).resolve_right
      (sub_ne_zero.mpr hd.symm)

end Toda.Asymptotic
