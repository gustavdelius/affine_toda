module

public import TodaChannel.Boundary
public import Mathlib.Analysis.Complex.SqrtDeriv

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

def momentum (M : ℝ) (z : ℂ) := -I * sqrt ((M:ℂ)^2-z)
def energy (M : ℝ) (b : ℂ) := (M:ℂ)^2-b^2
def Encloses (a c : ℝ) (w : ℂ) : Prop := a < w.re ∧ |w.im| < c

theorem frame_separation (hw : Encloses a c w) (hz : z ∈ frame a c) :
    min (w.re-a) (c-|w.im|) ≤ ‖z-w‖ := by
  rcases hz with h|h
  · refine (min_le_left _ _).trans ?_
    have p := abs_re_le_norm (z-w)
    rw [sub_re,h.1,abs_sub_comm,abs_of_pos (sub_pos.mpr hw.1)] at p
    exact p
  · refine (min_le_right _ _).trans ?_
    have p := abs_im_le_norm (z-w)
    rw [sub_im] at p
    rw [← h.2]
    exact (abs_sub_abs_le_abs_sub _ _).trans p

theorem frame_avoid (hw : Encloses a c w) (hz : z ∈ frame a c) : z ≠ w :=
  sub_ne_zero.mp (norm_pos_iff.mp ((lt_min (sub_pos.mpr hw.1)
    (sub_pos.mpr hw.2)).trans_le (frame_separation hw hz)))

theorem pole_good (hw : Encloses a c w) : Good a c t (fun z => (z-w)⁻¹) := by
  intro e
  refine (e.decay.norm.mul_const (min (w.re-a) (c-|w.im|))⁻¹).mono' ?_ ?_
  · have m := e.meas
    exact (show Measurable (along e (fun z => (z-w)⁻¹)) by unfold along weight; fun_prop).aestronglyMeasurable
  filter_upwards [e.inside] with x hx
  rw [along,norm_mul,norm_inv]
  apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
  simpa only [one_div] using one_div_le_one_div_of_le
    (lt_min (sub_pos.mpr hw.1) (sub_pos.mpr hw.2)) (frame_separation hw hx)

theorem frame_slit (ha : a < M^2) (hc : 0 < c) (hz : z ∈ frame a c) :
    (M:ℂ)^2-z ∈ slitPlane := by
  rw [← ofReal_pow,mem_slitPlane_iff,sub_re,sub_im,ofReal_im,ofReal_re]
  rcases hz with h|h
  · exact .inl (by linarith [h.1])
  · exact .inr (sub_ne_zero.mpr (abs_pos.mp (h.2.symm ▸ hc : 0 < |z.im|)).symm)

theorem right_sqrt (h : z ∈ slitPlane) : 0 < (sqrt z).re := by
  rw [Complex.sqrt,cpow_inv_two_re]
  refine Real.sqrt_pos.mpr (div_pos ?_ (by norm_num))
  rcases mem_slitPlane_iff.mp h with r | i
  · exact add_pos_of_nonneg_of_pos (norm_nonneg _) r
  · linarith [(abs_lt.mp (abs_re_lt_norm.mpr i)).1]

theorem momentum_sq (h : (M:ℂ)^2-z ∈ slitPlane) : momentum M z ^ 2 = z - (M:ℂ)^2 := by
  rw [momentum,mul_pow,neg_sq,I_sq,sqrt_eq_exp (slitPlane_ne_zero h),sq (exp _),
    ← exp_add,add_halves,exp_log (slitPlane_ne_zero h)]
  ring

theorem momentum_deriv (h : (M:ℂ)^2-z ∈ slitPlane) :
    HasDerivAt (momentum M) (I/(2*sqrt ((M:ℂ)^2-z))) z := by
  refine (((Complex.hasDerivAt_sqrt h).comp z
    ((hasDerivAt_id' z).const_sub ((M:ℂ)^2))).const_mul (-I)).congr_deriv ?_
  rw [neg_div,cpow_neg,one_div,← Complex.sqrt]
  ring

theorem momentum_inverse (h : z.im < 0) (M : ℝ) :
    (M:ℂ)^2 - ((M:ℂ)^2 + z^2) ∈ slitPlane ∧ momentum M ((M:ℂ)^2 + z^2) = z := by
  have p : (M:ℂ)^2 - ((M:ℂ)^2 + z^2) ∈ slitPlane := by
    rw [show (M:ℂ)^2 - ((M:ℂ)^2 + z^2) = -(z*z) by ring]
    by_cases r : z.re = 0
    · left
      rw [neg_re,mul_re,r]
      nlinarith
    · right
      rw [neg_im,mul_im,mul_comm z.im,← two_mul]
      exact neg_ne_zero.mpr (mul_ne_zero (by norm_num) (mul_ne_zero r h.ne))
  refine ⟨p,?_⟩
  have eq := momentum_sq p
  rw [add_sub_cancel_left] at eq
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp eq with e|e
  · exact e
  · have i := congrArg Complex.im e
    simp [momentum] at i
    have j := right_sqrt p
    simp at j
    linarith

end Toda.Channel
