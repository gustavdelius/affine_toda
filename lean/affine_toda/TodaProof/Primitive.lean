module

public import TodaAnalysis.Sobolev
public import Mathlib.MeasureTheory.Integral.DominatedConvergence

/-! Recover continuous representatives of primitives. Fubini over the
triangle t < x handles complex functions with only local integrability. -/
@[expose] public section
noncomputable section
namespace Toda.WeakDomain
open Toda.Domain MeasureTheory Set

theorem subtract {f g u v : ℝ → ℂ} (lf : LocallyIntegrable f volume)
    (lg : LocallyIntegrable g volume) (lu : LocallyIntegrable u volume)
    (lv : LocallyIntegrable v volume) (a : Weak f g) (b : Weak u v) :
    Weak (f-u) (g-v) := by
  intro φ hs hφ
  have cd := hφ.continuous_deriv le_rfl
  have i₁ : Integrable (fun x => f x * deriv φ x) :=
    lf.integrable_smul_right_of_hasCompactSupport cd hs.deriv
  have i₂ : Integrable (fun x => u x * deriv φ x) :=
    lu.integrable_smul_right_of_hasCompactSupport cd hs.deriv
  have i₃ : Integrable (fun x => g x * φ x) :=
    lg.integrable_smul_right_of_hasCompactSupport hφ.continuous hs
  have i₄ : Integrable (fun x => v x * φ x) :=
    lv.integrable_smul_right_of_hasCompactSupport hφ.continuous hs
  simp only [Pi.sub_apply, sub_mul]
  rw [integral_sub i₁ i₂, integral_sub i₃ i₄, a φ hs hφ, b φ hs hφ]
  abel

private theorem compact_primitive {g : ℝ → ℂ} (lg : Integrable g) :
    Weak (fun x => ∫ t in (0:ℝ)..x, g t) g := by
  intro φ hs hφ
  have d : Integrable (deriv φ) :=
    (hφ.continuous_deriv le_rfl).integrable_of_hasCompactSupport hs.deriv
  have dz : (∫ x, deriv φ x) = 0 :=
    integral_eq_zero_of_hasDerivAt_of_integrable
      (fun x => (hφ.differentiable one_ne_zero x).hasDerivAt) d
      (hφ.continuous.integrable_of_hasCompactSupport hs)
  let k := fun t x : ℝ => if t < x then g t * deriv φ x else 0
  have ki : Integrable (Function.uncurry k) (volume.prod volume) := by
    have hh : MeasurableSet {p : ℝ × ℝ | p.1 < p.2} :=
      measurableSet_lt measurable_fst measurable_snd
    have same : Function.uncurry k = {p : ℝ × ℝ | p.1 < p.2}.indicator
        (fun p => g p.1 * deriv φ p.2) := by
      funext p
      simp [k, indicator]
      rfl
    rw [same]
    exact (lg.mul_prod d).indicator hh
  let G := fun x => ∫ t in Iio x, g t
  have kt (t : ℝ) : (∫ x, k t x) = -(g t * φ t) := by
    have e : k t = (Ioi t).indicator (fun x => g t * deriv φ x) := by
      funext x
      simp [k, indicator]
    rw [e, integral_indicator measurableSet_Ioi, integral_const_mul,
      HasCompactSupport.integral_Ioi_deriv_eq hφ hs, mul_neg]
  have kx (x : ℝ) : (∫ t, k t x) = G x * deriv φ x := by
    have e : (fun t => k t x) = (Iio x).indicator (fun t => g t * deriv φ x) := by
      funext t
      simp [k, indicator]
    rw [e, integral_indicator measurableSet_Iio, integral_mul_const]
  have swap := integral_integral_swap (f := k) ki
  simp_rw [kt, kx, integral_neg] at swap
  have base (x : ℝ) : (∫ t in (0:ℝ)..x, g t) = G x - G 0 :=
    (intervalIntegral.integral_Iio_sub_Iio' lg.integrableOn lg.integrableOn).symm
  have ig : Integrable (fun x => G x * deriv φ x) := by
    simp_rw [← kx]
    exact ki.integral_prod_right
  simp_rw [base, sub_mul]
  rw [integral_sub ig (d.const_mul (G 0)), integral_const_mul, dz, mul_zero, sub_zero, swap]

theorem primitive {g : ℝ → ℂ} (lg : LocallyIntegrable g volume) :
    Continuous (fun x => ∫ t in (0:ℝ)..x, g t) ∧ Weak (fun x => ∫ t in (0:ℝ)..x, g t) g := by
  have li (a b : ℝ) : IntervalIntegrable g volume a b :=
    intervalIntegrable_iff.mpr ((lg.integrableOn_isCompact isCompact_uIcc).mono_set uIoc_subset_uIcc)
  refine ⟨intervalIntegral.continuous_primitive li 0, ?_⟩
  intro φ hs hφ
  have c : IsCompact (insert (0:ℝ) (tsupport φ ∪ tsupport (deriv φ))) :=
    (IsCompact.union hs hs.deriv).insert 0
  obtain ⟨a,ha⟩ := c.bddBelow
  obtain ⟨b,hb⟩ := c.bddAbove
  have sub : insert (0:ℝ) (tsupport φ ∪ tsupport (deriv φ)) ⊆ Icc a b :=
    fun x hx => ⟨ha hx,hb hx⟩
  let G := (Icc a b).indicator g
  have iG : Integrable G :=
    (integrable_indicator_iff measurableSet_Icc).mpr (lg.integrableOn_isCompact isCompact_Icc)
  have eq (x : ℝ) : G x * φ x = g x * φ x := by
    by_cases h : x ∈ tsupport φ
    · have hx := sub (mem_insert_of_mem _ (Or.inl h))
      rw [show G x = g x from indicator_of_mem hx _]
    · simp [image_eq_zero_of_notMem_tsupport h]
  have de (x : ℝ) : (∫ t in (0:ℝ)..x, G t) * deriv φ x =
      (∫ t in (0:ℝ)..x, g t) * deriv φ x := by
    by_cases h : x ∈ tsupport (deriv φ)
    · have hx := sub (mem_insert_of_mem _ (Or.inr h))
      have h0 := sub (mem_insert _ _)
      refine congrArg (· * deriv φ x) (intervalIntegral.integral_congr ?_)
      exact fun t ht => indicator_of_mem (uIcc_subset_Icc h0 hx ht) g
    · simp [image_eq_zero_of_notMem_tsupport h]
  have e := compact_primitive iG φ hs hφ
  simpa only [eq, de] using e

end Toda.WeakDomain
