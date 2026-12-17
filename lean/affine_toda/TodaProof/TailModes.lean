module

public import TodaProof.TailFilter
public import Mathlib.Analysis.Normed.Ring.Lemmas

/-! A linear threshold mode is handled by differencing once. All remaining
nondecaying modes can then be tested together at the fastest occupied rate. -/
@[expose] public section
noncomputable section
namespace Toda.Asymptotic
open Filter Topology MeasureTheory Complex Toda.Domain

private theorem normalized_error (b z a : ℂ) (hb : b.re ≤ z.re)
    (f : ℝ → ℂ) (h : Tendsto (fun x : ℝ => exp (-z*x) * f x) far (𝓝 a)) :
    Tendsto (fun x : ℝ => exp (-b*x) * f x - a * exp ((z-b)*x)) far (𝓝 0) := by
  have bound : ∀ᶠ x : ℝ in far, ‖exp ((z-b)*x)‖ ≤ 1 := by
    filter_upwards [far_le (Iic_mem_atBot (0:ℝ))] with x hx
    rw [norm_exp, Real.exp_le_one_iff, mul_re, ofReal_re, ofReal_im, mul_zero, sub_zero, sub_re]
    exact mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hb) hx
  have zero := h.sub_const a
  rw [sub_self] at zero
  have v := isBoundedUnder_le_mul_tendsto_zero
    (f := fun x : ℝ => exp ((z-b)*x)) ⟨1, eventually_map.mpr bound⟩ zero
  apply v.congr'
  refine Eventually.of_forall fun x => ?_
  dsimp only
  rw [mul_sub, ← mul_assoc, ← exp_add, show (z-b)*x + -z*x = -b*(x:ℂ) by ring, mul_comm a]

/-- Separate a leading rate in a finite expansion with relative o(1) errors. -/
theorem fastest (s : Finset ℂ) (b : ℂ) (hb : b ∈ s) (hneg : b.re ≤ 0)
    (hmin : ∀ z ∈ s, b.re ≤ z.re) (f : ℂ → ℝ → ℂ) (a : ℂ → ℂ)
    (h : ∀ z ∈ s, Tendsto (fun x : ℝ => exp (-z*x) * f z x) far (𝓝 (a z)))
    (l : Tendsto (fun x => ∑ z ∈ s, f z x) far (𝓝 0)) : a b = 0 := by
  classical
  have err := tendsto_finsetSum s fun z hz => normalized_error b z (a z) (hmin z hz) (f z) (h z hz)
  have full := normalized_error b 0 0 (by simpa using hneg) (fun x => ∑ z ∈ s, f z x) (by simpa using l)
  simp only [zero_mul, sub_zero] at full
  have t := full.sub err
  simp only [Finset.sum_const_zero, sub_zero, Finset.sum_sub_distrib, Finset.mul_sum,
    sub_sub_cancel] at t
  apply separate b (s.erase b) (Finset.notMem_erase _ _) (a b) a
  apply t.congr'
  refine Eventually.of_forall fun x => ?_
  dsimp only
  rw [← Finset.add_sum_erase _ _ hb, sub_self, zero_mul, exp_zero, mul_one]

private theorem shift_mode (z : ℂ) (f : ℝ → ℂ) (a : ℂ) (d : ℝ)
    (h : Tendsto (fun x : ℝ => exp (-z*x) * f x) far (𝓝 a)) :
    Tendsto (fun x : ℝ => exp (-z*x) * (f (x+d) - f x)) far (𝓝 (a * (exp (z*d) - 1))) := by
  have v := ((h.comp (far_translate d)).const_mul (exp (z*d))).sub h
  rw [mul_sub a, mul_one, mul_comm a]
  apply v.congr'
  refine Eventually.of_forall fun x => ?_
  simp only [Function.comp_def, mul_sub, ofReal_add, ← mul_assoc, ← exp_add]
  rw [show z*d + -z*((x:ℂ)+d) = -z*(x:ℂ) by ring]

private theorem shift_affine (g : ℝ → ℂ) (t u : ℂ) (d : ℝ)
    (h : Tendsto (fun x : ℝ => g x - x*t) far (𝓝 u)) :
    Tendsto (fun x : ℝ => g (x+d) - g x) far (𝓝 (d*t)) := by
  have v := ((h.comp (far_translate d)).sub h).add_const ((d:ℂ)*t)
  rw [sub_self, zero_add] at v
  apply v.congr'
  refine Eventually.of_forall fun x => ?_
  simp only [Function.comp_def, ofReal_add]
  ring

theorem fastest_with_threshold (s : Finset ℂ) (b : ℂ) (hb : b ∈ s) (h0 : 0 ∉ s)
    (hneg : b.re ≤ 0) (hmin : ∀ z ∈ s, b.re ≤ z.re)
    (f : ℂ → ℝ → ℂ) (a : ℂ → ℂ) (g : ℝ → ℂ) (t u : ℂ)
    (h : ∀ z ∈ s, Tendsto (fun x : ℝ => exp (-z*x) * f z x) far (𝓝 (a z)))
    (hg : Tendsto (fun x : ℝ => g x - x*t) far (𝓝 u))
    (l : Tendsto (fun x => g x + ∑ z ∈ s, f z x) far (𝓝 0)) : a b = 0 := by
  classical
  have bn : b ≠ 0 := fun e => h0 (e ▸ hb)
  obtain ⟨d,hd⟩ := diff_shift b bn
  let F := fun z x => if z = 0 then g (x+d) - g x else f z (x+d) - f z x
  let A := fun z => if z = 0 then (d:ℂ)*t else a z * (exp (z*d) - 1)
  have hn (z) (hz : z ∈ s) : z ≠ 0 := fun e => h0 (e ▸ hz)
  have v : A b = 0 := by
    have hm (z) (hz : z ∈ insert 0 s) : b.re ≤ z.re := by
      rcases Finset.mem_insert.mp hz with rfl|hz
      · simpa using hneg
      · exact hmin z hz
    refine fastest (insert 0 s) b (Finset.mem_insert_of_mem hb) hneg hm F A ?_ ?_
    · intro z hz
      rcases Finset.mem_insert.mp hz with rfl|hz
      · simpa [F, A] using shift_affine g t u d hg
      · simpa only [F, A, ite_eq_right (hn z hz)] using shift_mode z (f z) (a z) d (h z hz)
    · have v := (l.comp (far_translate d)).sub l
      rw [sub_zero] at v
      apply v.congr'
      refine Eventually.of_forall fun x => ?_
      dsimp only
      rw [Finset.sum_insert h0]
      have eq : ∑ z ∈ s, F z x = (∑ z ∈ s, f z (x+d)) - ∑ z ∈ s, f z x := by
        rw [← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun z hz => ite_eq_right (hn z hz)
      rw [eq]
      simp only [Function.comp_def, F, ite_true]
      ring
  simp only [A, ite_eq_right bn] at v
  exact (mul_eq_zero.mp v).resolve_right (sub_ne_zero.mpr hd)

theorem threshold_zero (g : ℝ → ℂ) (t u : ℂ)
    (hg : Tendsto (fun x : ℝ => g x - x*t) far (𝓝 u)) (l : Tendsto g far (𝓝 0)) :
    t = 0 ∧ u = 0 := by
  have e := tendsto_nhds_unique (shift_affine g t u 1 hg) ((l.comp (far_translate 1)).sub l)
  have ht : t = 0 := by simpa using e
  simp only [ht, mul_zero, sub_zero] at hg
  exact ⟨ht,tendsto_nhds_unique hg l⟩

end Toda.Asymptotic
