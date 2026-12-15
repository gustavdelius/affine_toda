module

public import LeeYang.Bulk
public import Mathlib.Tactic.Linarith

@[expose] public section

/-! Meromorphic orders, phase lines and the excited defect. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

open scoped ComplexConjugate

theorem T_meromorphic (b : ℂ) : Meromorphic (T b) := by
  intro p
  exact (S_meromorphic (p-(3-b)*d)).comp_analyticAt (x := p) (g := fun z => z - (3-b)*d)
    ((analyticAt_id (𝕜 := ℂ) (z := p)).sub (analyticAt_const (v := (3-b)*d)))

theorem Tbar_meromorphic (b : ℂ) : Meromorphic (Tbar b) := by
  intro p
  exact (S_meromorphic (p+(3-b)*d)).comp_analyticAt (x := p) (g := fun z => z + (3-b)*d)
    ((analyticAt_id (𝕜 := ℂ) (z := p)).add (analyticAt_const (v := (3-b)*d)))

theorem excited (b p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, S (z+(b+1)*d) * T b z = T (b+2) z ∧
      S (z-(b+1)*d) * Tbar b z = Tbar (b+2) z := by
  filter_upwards [(translate p ((b-1)*d)).eventually (S_bootstrap _),
    (translate p ((1-b)*d)).eventually (S_bootstrap _)] with z h k
  unfold T Tbar
  constructor
  · convert h using 1 <;> ring_nf
  · rw [mul_comm]
    convert k using 1 <;> ring_nf

theorem S_periodic : Function.Periodic S (2*π*I) := by
  intro z
  simp only [S, sinh_periodic z]

theorem T_period (b z : ℂ) : T (b+12) z = T b z ∧ Tbar (b+12) z = Tbar b z := by
  unfold T Tbar
  rw [show z-(3-(b+12))*d = z-(3-b)*d + 2*π*I by unfold d; ring,
      show z+(3-(b+12))*d = z+(3-b)*d - 2*π*I by unfold d; ring,
      S_periodic _, S_periodic.sub_eq]
  exact ⟨rfl,rfl⟩

theorem orientation (b z : ℂ) : T (6-b) z = Tbar b z ∧ Tbar (6-b) z = T b z := by
  unfold T Tbar
  constructor <;> ring_nf

theorem sinh_two_d : sinh (2*d) = (Real.sin (π/3) : ℂ) * I := by
  rw [show 2*d = ((π/3 : ℝ) : ℂ)*I by push_cast; unfold d; ring, sinh_mul_I, ofReal_sin]

theorem sin_third_ne : Real.sin (π/3) ≠ 0 :=
  (Real.sin_pos_of_pos_of_lt_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])).ne'

theorem S_hermitian (z : ℂ) : conj (S z) = S (-conj z) := by
  rw [S_formula, S_formula, sinh_neg, sinh_two_d, map_div₀, map_add, map_sub,
      ← sinh_conj, map_mul, conj_ofReal, conj_I, mul_neg, ← sub_eq_add_neg, sub_neg_eq_add]
  rw [show -sinh (conj z) + (Real.sin (π/3) : ℂ)*I =
    -(sinh (conj z) - (Real.sin (π/3) : ℂ)*I) by ring,
    show -sinh (conj z) - (Real.sin (π/3) : ℂ)*I =
    -(sinh (conj z) + (Real.sin (π/3) : ℂ)*I) by ring, neg_div_neg_eq]

private theorem S_phase_aux (z : ℂ) (hz : conj (sinh z) = sinh z) : ‖S z‖ = 1 := by
  have hne : sinh z - (Real.sin (π/3) : ℂ)*I ≠ 0 := by
    intro h
    rw [sub_eq_zero.mp h, map_mul, conj_ofReal, conj_I, mul_neg] at hz
    exact neg_ne_self.mpr (mul_ne_zero (ofReal_ne_zero.mpr sin_third_ne) I_ne_zero) hz
  have h : conj (sinh z - (Real.sin (π/3) : ℂ)*I) = sinh z + (Real.sin (π/3) : ℂ)*I := by
    rw [map_sub, hz, map_mul, conj_ofReal, conj_I, mul_neg, sub_neg_eq_add]
  rw [S_formula, sinh_two_d, norm_div, ← h, norm_conj, div_self (norm_ne_zero_iff.mpr hne)]

theorem S_phase (t : ℝ) : ‖S t‖ = 1 := by
  apply S_phase_aux
  rw [← sinh_conj, conj_ofReal]

/-- Re b = 3 mod 6 is the union of the two lines ±3 mod 12. -/
theorem transmission_phase (t : ℝ) (b : ℂ) (n : ℤ) (hb : b.re = 3 + 6*n) :
    ‖T b t‖ = 1 ∧ ‖Tbar b t‖ = 1 := by
  have e : conj b = (6+12*(n:ℂ))-b := by
    apply Complex.ext <;> simp [hb]
    ring
  have hd : conj d = -d := by simp [d, map_ofNat, neg_div]
  constructor
  · apply S_phase_aux
    rw [← sinh_conj, map_sub, conj_ofReal, map_mul, map_sub, map_ofNat, e, hd,
      show (t:ℂ) - (3 - (6 + 12*n - b)) * -d =
        t - (3-b)*d + (-n:ℤ)*(2*π*I) by push_cast; unfold d; ring,
      sinh_periodic.int_mul (-n) _]
  · apply S_phase_aux
    rw [← sinh_conj, map_add, conj_ofReal, map_mul, map_sub, map_ofNat, e, hd,
      show (t:ℂ) + (3 - (6 + 12*n - b)) * -d =
        t + (3-b)*d + (n:ℤ)*(2*π*I) by unfold d; ring,
      sinh_periodic.int_mul n _]

theorem Tbar_pole (b : ℂ) : meromorphicOrderAt (Tbar b) ((b+1)*d) = -1 := by
  let p := (b+1)*d
  let f : ℂ → ℂ := fun z => sinh (z+(3-b)*d)
  have hf : AnalyticAt ℂ f p := analyticAt_sinh.comp
    ((analyticAt_id (𝕜 := ℂ) (z := p)).add (analyticAt_const (v := (3-b)*d)))
  have ep : p+(3-b)*d = -(2*d)+π*I := by unfold p d; ring
  have hv : f p = sinh (2*d) := by
    unfold f
    rw [ep, sinh_add_pi_mul_I, sinh_neg, neg_neg]
  have ha : AnalyticAt ℂ (fun z => f z + sinh (2*d)) p := hf.add (analyticAt_const (v := sinh (2*d)))
  have hs : AnalyticAt ℂ (fun z => f z - sinh (2*d)) p := hf.sub (analyticAt_const (v := sinh (2*d)))
  have hn : f p + sinh (2*d) ≠ 0 := by
    rw [hv, ← two_mul, sinh_two_d]
    exact mul_ne_zero (by norm_num) (mul_ne_zero (ofReal_ne_zero.mpr sin_third_ne) I_ne_zero)
  have hd : deriv (fun z => f z - sinh (2*d)) p ≠ 0 := by
    have v := (((hasDerivAt_id' p).add_const ((3-b)*d)).csinh.sub_const (sinh (2*d))).deriv
    unfold f
    rw [v, ep, cosh_add_pi_mul_I, cosh_neg,
        show 2*d = ((π/3 : ℝ) : ℂ)*I by push_cast; unfold d; ring,
        cosh_mul_I, ← ofReal_cos, Real.cos_pi_div_three]
    norm_num
  have he : Tbar b = (fun z => f z + sinh (2*d)) / (fun z => f z - sinh (2*d)) :=
    funext fun z => S_formula _
  change meromorphicOrderAt (Tbar b) p = _
  rw [he, meromorphicOrderAt_div ha.meromorphicAt hs.meromorphicAt,
      ha.meromorphicOrderAt_eq, hs.meromorphicOrderAt_eq,
      ha.analyticOrderAt_eq_zero.mpr hn,
      hs.analyticOrderAt_eq_one_of_zero_deriv_ne_zero (sub_eq_zero.mpr hv) hd]
  simp

end Toda.LeeYang
