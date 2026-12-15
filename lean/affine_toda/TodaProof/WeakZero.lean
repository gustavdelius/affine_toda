module

public import TodaAnalysis.Sobolev
public import Mathlib.Analysis.Calculus.BumpFunction.InnerProduct
public import Mathlib.Analysis.Calculus.BumpFunction.Normed
public import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff

/-! A locally integrable function with vanishing weak derivative is
constant almost everywhere. Test the primitive of each mean-zero test. -/
@[expose] public section
noncomputable section
namespace Toda.WeakDomain
open MeasureTheory Set Function

private theorem primitive {g : ℝ → ℝ} (cg : Continuous g) (sg : HasCompactSupport g)
    (ig : ∫ x, g x = 0) :
    ∃ φ : ℝ → ℂ, HasCompactSupport φ ∧ ContDiff ℝ 1 φ ∧ deriv φ = fun x => (g x : ℂ) := by
  obtain ⟨a,ha⟩ := sg.isCompact.bddBelow
  obtain ⟨b,hb⟩ := sg.isCompact.bddAbove
  let F := fun x => ∫ y in (a-1)..x, g y
  have bounds (y : ℝ) (hy : y ∈ support g) : y ∈ Ioc (a-1) b :=
    ⟨lt_of_lt_of_le (sub_lt_self a one_pos) (ha (subset_tsupport g hy)),
      hb (subset_tsupport g hy)⟩
  have compact : HasCompactSupport F := by
    apply HasCompactSupport.of_support_subset_isCompact (isCompact_Icc (a := a-1) (b := b))
    intro x hx
    change F x ≠ 0 at hx
    constructor
    · by_contra! h
      apply hx
      unfold F
      rw [intervalIntegral.integral_of_ge h.le, neg_eq_zero]
      apply setIntegral_eq_zero_of_forall_eq_zero
      intro y hy
      by_contra hy'
      exact (bounds y hy').1.not_ge hy.2
    · by_contra! h
      apply hx
      have sub : support g ⊆ Ioc (a-1) x := fun y hy =>
        ⟨(bounds y hy).1, (bounds y hy).2.trans h.le⟩
      exact (intervalIntegral.integral_eq_integral_of_support_subset sub).trans ig
  let φ := fun x => (F x : ℂ)
  have d (x) : HasDerivAt φ (g x : ℂ) x :=
    (intervalIntegral.integral_hasDerivAt_right (cg.intervalIntegrable (a-1) x)
      cg.aestronglyMeasurable.stronglyMeasurableAtFilter cg.continuousAt).ofReal_comp
  have e : deriv φ = fun x => (g x : ℂ) := funext fun x => (d x).deriv
  refine ⟨φ, compact.comp_left (g := Complex.ofReal) Complex.ofReal_zero,
    contDiff_one_iff_deriv.mpr ⟨fun x => (d x).differentiableAt, ?_⟩, e⟩
  rw [e]
  exact Complex.continuous_ofReal.comp cg

variable {f : ℝ → ℂ}

theorem mean_zero (h : Toda.Domain.Weak f 0) {g : ℝ → ℝ}
    (cg : Continuous g) (sg : HasCompactSupport g) (ig : ∫ x, g x = 0) :
    ∫ x, g x • f x = 0 := by
  obtain ⟨φ,s,c,e⟩ := primitive cg sg ig
  have v := h φ s c
  rw [e] at v
  simp only [Pi.zero_apply, zero_mul, integral_zero, neg_zero] at v
  simpa only [Complex.real_smul, mul_comm] using v

theorem constant (lf : LocallyIntegrable f volume) (h : Toda.Domain.Weak f 0) :
    ∃ c : ℂ, f =ᵐ[volume] (fun _ => c) := by
  let B : ContDiffBump (0 : ℝ) := ⟨1,2,one_pos,by norm_num⟩
  let η := B.normed volume
  let c := ∫ x, η x • f x
  refine ⟨c, ae_eq_of_integral_contDiff_smul_eq lf
    (show LocallyIntegrable (fun _ : ℝ => c) volume from continuous_const.locallyIntegrable) ?_⟩
  intro g dg sg
  let t := ∫ x, g x
  have ci : Continuous η := B.continuous_normed
  have si : HasCompactSupport η := B.hasCompactSupport_normed
  have ei : ∫ x, η x = 1 := B.integral_normed
  have st : HasCompactSupport (fun x => t * η x) :=
    si.comp_left (g := fun y => t*y) (mul_zero t)
  have it : Integrable (fun x => t * η x) volume :=
    (continuous_const.mul ci).integrable_of_hasCompactSupport st
  have e : ∫ x, g x - t * η x = 0 := by
    rw [integral_sub (dg.continuous.integrable_of_hasCompactSupport sg)
      it,
      integral_const_mul, ei, mul_one]
    exact sub_self _
  have v := mean_zero h (g := fun x => g x - t * η x)
    (dg.continuous.sub (continuous_const.mul ci)) (sg.sub st) e
  have ig := lf.integrable_smul_left_of_hasCompactSupport dg.continuous sg
  have ii := lf.integrable_smul_left_of_hasCompactSupport ci si
  simp only [sub_smul, mul_smul] at v
  rw [integral_sub ig (ii.fun_smul t), integral_smul, sub_eq_zero] at v
  rw [integral_smul_const]
  exact v

end Toda.WeakDomain
