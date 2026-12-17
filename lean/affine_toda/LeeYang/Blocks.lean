module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Analysis.Meromorphic.Order
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Ring

@[expose] public section

/-! Lee–Yang units. The block parameter is measured in sixths of iπ.
Algebraic rearrangements valid for total division are pointwise. Cancellations
are performed only where factors are nonzero. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

def d : ℂ := π * I / 6
def B (x z : ℂ) := sinh ((z + x*d)/2) / sinh ((z - x*d)/2)
def pair (f : ℂ → ℂ) (s z : ℂ) := f (z + s*d) * f (z - s*d)

theorem six_d : 6*d = π * I := by unfold d; ring

theorem at_regular {f g : ℂ → ℂ} {p : ℂ} (e : ∀ᶠ z in 𝓝[≠] p, f z = g z)
    (hf : ContinuousAt f p) (hg : ContinuousAt g p) : f p = g p :=
  tendsto_nhds_unique_of_eventuallyEq (hf.tendsto.mono_left nhdsWithin_le_nhds)
    (hg.tendsto.mono_left nhdsWithin_le_nhds) e

theorem translate (p a : ℂ) :
    Tendsto (fun z => z + a) (𝓝[≠] p) (𝓝[≠] (p+a)) :=
  ((hasDerivAt_id' p).add_const a).tendsto_nhdsNE one_ne_zero

theorem shift (x s z : ℂ) : pair (B x) s z = B (x+s) z * B (x-s) z := by
  unfold pair B
  rw [div_mul_div_comm, div_mul_div_comm]
  ring_nf

theorem param_neg (x z : ℂ) : B (-x) z = (B x z)⁻¹ := by
  simp [B, sub_eq_add_neg, inv_div]

theorem rapidity_neg (x z : ℂ) : B x (-z) = (B x z)⁻¹ := by
  unfold B
  rw [show (-z + x*d)/2 = -((z-x*d)/2) by ring,
      show (-z - x*d)/2 = -((z+x*d)/2) by ring, sinh_neg, sinh_neg, neg_div_neg_eq, inv_div]

theorem period (x z : ℂ) : B (x+12) z = B x z := by
  unfold B
  rw [show (z+(x+12)*d)/2 = (z+x*d)/2 + π*I by rw [← six_d]; ring,
      show (z-(x+12)*d)/2 = (z-x*d)/2 - π*I by rw [← six_d]; ring,
      sinh_add_pi_mul_I, sinh_sub_pi_mul_I, neg_div_neg_eq]

theorem complement (x z : ℂ) : B (12-x) z = (B x z)⁻¹ := by
  rw [show 12-x = -x+12 by ring, period, param_neg]

theorem block_crossing (x z : ℂ) : B x (π*I-z) = -B (6-x) z := by
  unfold B
  rw [show (π*I-z+x*d)/2 = -((z+(6-x)*d)/2)+π*I by rw [← six_d]; ring,
      show (π*I-z-x*d)/2 = -((z-(6-x)*d)/2) by rw [← six_d]; ring,
      sinh_add_pi_mul_I, sinh_neg, sinh_neg, neg_neg, div_neg]

theorem half_add (z : ℂ) : sinh (z+3*d) = cosh z * I := by
  rw [show 3*d = ((π/2 : ℝ) : ℂ)*I by push_cast; unfold d; ring, sinh_add,
      sinh_mul_I, cosh_mul_I, ← ofReal_sin, ← ofReal_cos, Real.cos_pi_div_two,
      Real.sin_pi_div_two]
  simp

theorem half_sub (z : ℂ) : sinh (z-3*d) = -(cosh z * I) := by
  rw [show z-3*d = -(-z+3*d) by ring, sinh_neg, half_add, cosh_neg]

theorem half_block (x z : ℂ) :
    B (x+6) z = -(cosh ((z+x*d)/2) / cosh ((z-x*d)/2)) := by
  unfold B
  rw [show (z+(x+6)*d)/2 = (z+x*d)/2 + 3*d by ring,
      show (z-(x+6)*d)/2 = (z-x*d)/2 - 3*d by ring, half_add, half_sub,
      div_neg, mul_div_mul_right _ _ I_ne_zero]

theorem double_block (x z : ℂ) : B (2*x) (2*z) = -(B x z * B (x+6) z) := by
  rw [half_block, mul_neg, neg_neg]
  unfold B
  rw [show (2*z+2*x*d)/2 = 2*((z+x*d)/2) by ring,
      show (2*z-2*x*d)/2 = 2*((z-x*d)/2) by ring,
      sinh_two_mul, sinh_two_mul, mul_assoc, mul_assoc, div_mul_div_comm,
      mul_div_mul_left _ _ (by norm_num : (2:ℂ) ≠ 0)]

theorem sinh_off {f : ℂ → ℂ} {p a : ℂ} (hf : HasDerivAt f a p) (ha : a ≠ 0) :
    ∀ᶠ z in 𝓝[≠] p, sinh (f z) ≠ 0 := by
  by_cases h : sinh (f p) = 0
  · have hc : cosh (f p) ≠ 0 := by
      intro he
      simpa [he, h] using cosh_sq_sub_sinh_sq (f p)
    exact hf.csinh.eventually_ne (mul_ne_zero hc ha)
  · exact (hf.csinh.continuousAt.eventually_ne h).filter_mono nhdsWithin_le_nhds

theorem block_off (x p : ℂ) : ∀ᶠ z in 𝓝[≠] p, B x z ≠ 0 := by
  filter_upwards [sinh_off (((hasDerivAt_id' p).add_const (x*d)).div_const 2) (by norm_num),
    sinh_off (((hasDerivAt_id' p).sub_const (x*d)).div_const 2) (by norm_num)] with z h k
  exact div_ne_zero h k

theorem block_zero (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, B 0 z = 1 := by
  filter_upwards [block_off 0 p] with z h
  simp only [B, zero_mul, add_zero, sub_zero] at *
  exact div_self (left_ne_zero_of_mul (by rwa [← div_eq_mul_inv]))

theorem block_six (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, B 6 z = -1 := by
  filter_upwards [block_off 6 p] with z h
  have e : B 6 z = -(cosh (z/2) / cosh (z/2)) := by simpa using half_block 0 z
  rw [e] at h ⊢
  by_cases hz : cosh (z/2) = 0
  · simp [hz] at h
  rw [div_self hz]

theorem block_meromorphic (x : ℂ) : Meromorphic (B x) := by
  intro p
  exact (analyticAt_sinh.comp (((analyticAt_id (𝕜 := ℂ) (z := p)).add
    (analyticAt_const (v := x*d))).div_const (c := 2))).meromorphicAt.div
    (analyticAt_sinh.comp (((analyticAt_id (𝕜 := ℂ) (z := p)).sub
    (analyticAt_const (v := x*d))).div_const (c := 2))).meromorphicAt

end Toda.LeeYang
