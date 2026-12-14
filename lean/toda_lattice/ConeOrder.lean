import ConeRadius
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {X : Type} {T : H →L[ℂ] H} {r s : ℝ}

def pos (v : X → H) (x : H) := ∀ p, 0 ≤ (inner ℂ (v p) x).re

omit [CompleteSpace H] in
theorem coordinate_bound (v x : H) (A : H →L[ℂ] H) :
    |(inner ℂ v (A x)).re| ≤ (‖v‖ * ‖x‖) * ‖A‖ := by
  refine (Complex.abs_re_le_norm _).trans ((norm_inner_le_norm _ _).trans ?_)
  exact (mul_le_mul_of_nonneg_left (A.le_opNorm x) (norm_nonneg v)).trans_eq (by ring)

variable {v : X → H} (pres : ∀ x, pos v x → pos v (T x))
  (rad : spectralRadius ℂ T = ENNReal.ofReal r) (hr : 0 ≤ r)
include pres rad hr

theorem resolvent_positive (hs : r < s) {x : H} (hx : pos v x) :
    pos v (resolvent T (s:ℂ) x) := by
  have hsp := hr.trans_lt hs
  have hu : (s:ℂ) ∈ resolventSet ℂ T := by
    apply spectrum.mem_resolventSet_of_spectralRadius_lt
    rw [rad, ENNReal.coe_nnreal_eq, coe_nnNorm, Complex.norm_real, Real.norm_eq_abs,
      abs_of_pos hsp]
    exact (ENNReal.ofReal_lt_ofReal_iff hsp).mpr hs
  let y := resolvent T (s:ℂ) x
  have he : (s:ℂ) • y - T y = x := resolvent_left hu x
  have hpow (n : ℕ) : pos v ((T^n) x) := by
    induction n with
    | zero => simpa using hx
    | succ n ih => rw [pow_succ']; exact pres _ ih
  intro p
  change 0 ≤ (inner ℂ (v p) y).re
  by_contra! h
  apply growth_obstruction rad hr hs (neg_pos.mpr h) (‖v p‖ * ‖y‖)
  intro n
  refine le_trans ?_ ((neg_le_abs _).trans (coordinate_bound (v p) y (T^n)))
  induction n with
  | zero => simp
  | succ n ih =>
    have he' : (s:ℂ) • ((T^n) y) - (T^(n+1)) y = (T^n) x := by
      rw [← he, map_sub, map_smul, pow_succ]; rfl
    have ha := hpow n p
    rw [← he',inner_sub_right,inner_smul_right,Complex.sub_re,Complex.mul_re,
      Complex.ofReal_re,Complex.ofReal_im] at ha
    rw [pow_succ',mul_assoc]
    linarith [mul_le_mul_of_nonneg_left ih hsp.le]

theorem cone_spectrum {x : H} (hx : pos v (T x - (r:ℂ) • x))
    (hp : ∃ p, 0 < (inner ℂ (v p) x).re) : (r:ℂ) ∈ spectrum ℂ T := by
  by_contra h
  have hu : (r:ℂ) ∈ resolventSet ℂ T := spectrum.notMem_iff.mp h
  obtain ⟨p,hp⟩ := hp
  let w := T x - (r:ℂ) • x
  have hc : ContinuousAt (fun t : ℝ => resolvent T (t:ℂ)) r :=
    (spectrum.hasDerivAt_resolvent_const_left hu).continuousAt.comp
      Complex.continuous_ofReal.continuousAt
  have hl : ContinuousAt (fun t : ℝ => (inner ℂ (v p) (resolvent T (t:ℂ) w)).re) r :=
    by fun_prop (disch := assumption)
  have ha : 0 ≤ (inner ℂ (v p) (resolvent T (r:ℂ) w)).re :=
    ge_of_tendsto (hl.continuousWithinAt (s := Set.Ioi r)) (by
      filter_upwards [self_mem_nhdsWithin] with t ht
      exact resolvent_positive pres rad hr ht hx p)
  have he : resolvent T (r:ℂ) w = -x := by
    unfold w
    rw [← neg_sub, map_neg, resolvent_right hu]
  rw [he,inner_neg_right,Complex.neg_re] at ha
  linarith

end Toda.Transfer
