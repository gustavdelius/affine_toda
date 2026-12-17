import PlanePair
import ConeOrder
open Filter Topology ContinuousLinearMap MeasureTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {X : Type} {T : H →L[ℂ] H} {r s : ℝ}
open InnerProductSpace
variable [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

namespace Pair
variable (F : Pair μ H)

def positive : Prop := ∀ p q, (inner ℂ (F.v p) (F.u q)).im = 0 ∧
  0 < (inner ℂ (F.v p) (F.u q)).re

def k (p q : X) := (inner ℂ (F.v p) (F.u q)).re

variable {F} (hg : F.positive)
include hg

omit [CompleteSpace H] in
omit [IsProbabilityMeasure μ] in
theorem real_part (x : H) (p q : X) :
    (inner ℂ (F.v q) x * inner ℂ (F.v p) (F.u q)).re =
      (inner ℂ (F.v q) x).re * F.k p q := by
  rw [Complex.mul_re,(hg p q).1,mul_zero,sub_zero]; rfl

omit [CompleteSpace H] in
theorem int_coord (x : H) (p : X) :
    Integrable (fun q => (inner ℂ (F.v q) x).re * F.k p q) μ := by
  simp_rw [← real_part hg]
  exact (F.int_scalar x (F.v p)).re

theorem coord (x : H) (p : X) :
    (inner ℂ (F.v p) (F.op x)).re =
      ∫ q, (inner ℂ (F.v q) x).re * F.k p q ∂μ := by
  rw [matrix_element]
  simp_rw [← real_part hg]
  exact (integral_re (F.int_scalar x (F.v p))).symm

theorem preserves (x : H) (hx : pos F.v x) : pos F.v (F.op x) := by
  intro p
  rw [coord hg]
  exact integral_nonneg (fun q => mul_nonneg (hx q) (hg p q).2.le)

theorem radius_pos (rad : spectralRadius ℂ F.op = ENNReal.ofReal r) (hr : 0 ≤ r)
    {S : Set X} (hS : MeasurableSet S) (hs : 0 < μ.real S) {d : ℝ} (hd : 0 < d)
    (hl : ∀ p ∈ S, ∀ q ∈ S, d ≤ F.k p q) : 0 < r := by
  obtain ⟨p,hp⟩ := nonempty_of_measure_ne_zero (μ := μ) (s := S)
    (by intro h; simp [Measure.real,h] at hs)
  let x := F.u p
  have hpos (n : ℕ) : pos F.v ((F.op^n) x) := by
    induction n with
    | zero => rw [pow_zero]; exact fun t => (hg t p).2.le
    | succ n ih => rw [pow_succ']; exact preserves hg _ ih
  let a := d * μ.real S
  have low (n : ℕ) (t : X) (ht : t ∈ S) :
      a^n * d ≤ (inner ℂ (F.v t) ((F.op^n) x)).re := by
    induction n generalizing t with
    | zero => rw [pow_zero,pow_zero,one_mul]; exact hl t ht p hp
    | succ n ih =>
      rw [pow_succ',pow_succ']
      change a * a^n * d ≤ (inner ℂ (F.v t) (F.op ((F.op^n) x))).re
      rw [coord hg]
      have hi := int_coord hg ((F.op^n) x) t
      refine le_trans ?_ (setIntegral_le_integral hi
        (Eventually.of_forall fun q => mul_nonneg (hpos n q) (hg t q).2.le) (s := S))
      refine le_trans ?_ (setIntegral_mono_on (integrable_const (a^n*d*d)) hi.integrableOn
        ?_ (fun q hq => mul_le_mul (ih q hq) (hl t ht q hq) hd.le (hpos n q)))
      · rw [setIntegral_const,smul_eq_mul]; unfold a; exact le_of_eq (by ring)
      · exact hS
  by_contra! h
  apply growth_obstruction rad hr (h.trans_lt (mul_pos hd hs)) hd (‖F.v p‖ * ‖x‖)
  exact fun n => (low n p hp).trans ((le_abs_self _).trans (coordinate_bound _ _ _))

end Pair
end Toda.Transfer
