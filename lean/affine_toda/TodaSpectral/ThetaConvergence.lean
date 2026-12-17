module

public import TodaSpectral.ThetaEnergy
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex Filter Topology MeasureTheory Set

private theorem tail_mul {f g : ℝ → ℂ} {l : Filter ℝ} {z : ℂ}
    (hf : IntegrableAtFilter f l) (hg : Continuous g) (ht : Tendsto g l (𝓝 z)) :
    IntegrableAtFilter (fun x => f x * g x) l := by
  obtain ⟨s,hs,hf⟩ := hf
  let C := ‖z‖ + 1
  have he : ∀ᶠ x in l, ‖g x‖ ≤ C :=
    ht.norm.eventually_le_const (show ‖z‖ < C by unfold C; linarith)
  refine ⟨s ∩ {x | ‖g x‖ ≤ C}, inter_mem hs he, ?_⟩
  have hi := hf.mono_set (inter_subset_left (t := {x | ‖g x‖ ≤ C}))
  exact Integrable.mul_bdd (c := C) hi hg.aestronglyMeasurable
    ((ae_restrict_iff (measurableSet_le hg.norm.measurable measurable_const)).mpr
      (ae_of_all _ fun _ hx => hx.2))

private theorem tail_sum {K : Type*} (s : Finset K) (f : K → ℝ → ℂ) (l : Filter ℝ)
    (hf : ∀ i, IntegrableAtFilter (f i) l) :
    IntegrableAtFilter (fun x => ∑ i ∈ s, f i x) l := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    exact integrableAtFilter_zero
  | @insert i s h ih =>
    simp only [Finset.sum_insert h]
    exact (hf i).add ih

section Quotient
variable {K : Type*} [Fintype K]

private theorem continuous_sum (a c : K → ℂ) : Continuous (exponentialSum a c) :=
  continuous_iff_continuousAt.mpr fun x => (derivative_sum a c x).continuousAt

private theorem rescale (a c : K → ℂ) (p : K) (x : ℝ) :
    exponentialSum (fun i => a i - a p) c x = exponentialSum a c x / exp (a p * x) := by
  simp only [exponentialSum, Finset.sum_div, sub_mul, exp_sub, mul_div_assoc]

private theorem tail_derivative (a c : K → ℂ) (p : K) (l : Filter ℝ)
    (dec : ∀ i, i ≠ p → IntegrableAtFilter (fun x : ℝ => exp ((a i - a p)*x)) l) :
    IntegrableAtFilter (exponentialSum (fun i => a i - a p)
      (fun i => c i * (a i - a p))) l := by
  unfold exponentialSum
  refine tail_sum _ _ _ ?_
  intro i
  by_cases hi : i = p
  · subst i
    simp only [sub_self, mul_zero, zero_mul]
    exact integrableAtFilter_zero
  · exact (dec i hi).smul (c i * (a i - a p))

private theorem derivative_ratio (a n c : K → ℂ) (reg : ∀ x, exponentialSum a c x ≠ 0) :
    deriv (fun x => exponentialSum a n x / exponentialSum a c x) =
    fun x => exponentialSum a (fun i => n i * a i) x * (exponentialSum a c x)⁻¹ -
      exponentialSum a (fun i => c i * a i) x *
        (exponentialSum a n x / exponentialSum a c x ^ 2) := by
  funext x
  rw [((derivative_sum a n x).fun_div (derivative_sum a c x) (reg x)).deriv]
  field_simp [reg x]

theorem ratio_tail (a n c : K → ℂ) (p : K) (l : Filter ℝ) (hp : c p ≠ 0)
    (reg : ∀ x, exponentialSum a c x ≠ 0)
    (dom : ∀ i, i ≠ p → Tendsto (fun x => (a i - a p).re * x) l atBot)
    (dec : ∀ i, i ≠ p → IntegrableAtFilter (fun x : ℝ => exp ((a i - a p)*x)) l) :
    IntegrableAtFilter (deriv (fun x => exponentialSum a n x / exponentialSum a c x)) l := by
  let b := fun i => a i - a p
  have h (w : K → ℂ) : Tendsto (exponentialSum b w) l (𝓝 (w p)) := by
    have e : exponentialSum b w = fun x => exponentialSum a w x / exp (a p * x) :=
      funext (rescale a w p)
    rw [e]
    exact leading a w p l dom
  have hc (x : ℝ) : exponentialSum b c x ≠ 0 := by
    rw [show exponentialSum b c x = _ from rescale a c p x]
    exact div_ne_zero (reg x) (exp_ne_zero _)
  have e : (fun x => exponentialSum a n x / exponentialSum a c x) =
      fun x => exponentialSum b n x / exponentialSum b c x := by
    funext x
    simp only [b, rescale, div_div_div_cancel_right₀ (exp_ne_zero _)]
  rw [e, derivative_ratio b n c hc]
  exact (tail_mul (tail_derivative a n p l dec) ((continuous_sum b c).inv₀ hc)
    ((h c).inv₀ hp)).sub (tail_mul (tail_derivative a c p l dec)
      ((continuous_sum b n).div ((continuous_sum b c).pow 2) (fun x => pow_ne_zero _ (hc x)))
      ((h n).div ((h c).pow 2) (pow_ne_zero _ hp)))

/-- Absolute integrability of the derivative of a quotient of finite exponential
sums with a common set of slopes and unique extrema of their real parts. -/
theorem ratio_integrable (a n c : K → ℂ) (p q : K)
    (hp : c p ≠ 0) (hq : c q ≠ 0) (reg : ∀ x, exponentialSum a c x ≠ 0)
    (min : ∀ i, i ≠ p → 0 < (a i - a p).re)
    (max : ∀ i, i ≠ q → (a i - a q).re < 0) :
    Integrable (deriv (fun x => exponentialSum a n x / exponentialSum a c x)) := by
  apply integrable_iff_integrableAtFilter_atBot_atTop.mpr
  refine ⟨⟨ratio_tail a n c p atBot hp reg ?_ ?_, ratio_tail a n c q atTop hq reg ?_ ?_⟩, ?_⟩
  · exact fun i hi => (tendsto_const_mul_atBot_of_pos (min i hi)).mpr tendsto_id
  · exact fun i hi => ⟨Iic 0, Iic_mem_atBot _, integrableOn_exp_mul_complex_Iic (min i hi) _⟩
  · exact fun i hi => (tendsto_const_mul_atBot_of_neg (max i hi)).mpr tendsto_id
  · exact fun i hi => ⟨Ioi 0, Ioi_mem_atTop _, integrableOn_exp_mul_complex_Ioi (max i hi) _⟩
  · rw [derivative_ratio a n c reg]
    exact ((continuous_sum a _).mul ((continuous_sum a c).inv₀ reg) |>.sub
      ((continuous_sum a _).mul ((continuous_sum a n).div ((continuous_sum a c).pow 2)
        (fun x => pow_ne_zero _ (reg x))))).locallyIntegrable

end Quotient

end Toda.Theta
