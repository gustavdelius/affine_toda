module

public import TodaChannel.Boundary
public import TodaChannel.Residue
public import Mathlib.MeasureTheory.Integral.Prod

/-! The contour surrounds the entire continuum above d. A uniform
separation from the frame gives absolute integrability for the exchange
of the contour and momentum integrals. -/
@[expose] public section
noncomputable section
namespace Toda.Channel
open Complex MeasureTheory Set Sector Filter

variable {a c t d : ℝ} {E : ℝ → ℝ} {g : ℝ → ℂ}

def mixture (E : ℝ → ℝ) (g : ℝ → ℂ) (z : ℂ) :=
  ∫ k in Ioi (0:ℝ), g k * (z - ↑(E k))⁻¹

def jointPole (e : Edge a c t) (E : ℝ → ℝ) (g : ℝ → ℂ) (x k : ℝ) :=
  g k * along e (fun z => (z - ↑(E k))⁻¹) x

theorem frame_gap {z : ℂ} (hz : z ∈ frame a c) {r : ℝ} (hr : d ≤ r) :
    min (d-a) c ≤ ‖z - (r:ℂ)‖ := by
  rcases hz with h|h
  · rw [norm_sub_rev]
    refine (min_le_left _ _).trans (le_trans ?_ (Complex.re_le_norm _))
    rw [sub_re,ofReal_re,h.1]
    linarith
  · refine (min_le_right _ _).trans (le_trans ?_ (Complex.abs_im_le_norm _))
    rw [sub_im,ofReal_im,sub_zero,h.2]

variable (ha : a < d) (hc : 0 < c) (ht : 0 < t)
  (ce : Continuous E) (le : ∀ k, d ≤ E k) (hg : IntegrableOn g (Ioi 0))
include ha hc ce le hg

theorem integrable_jointPole (e : Edge a c t) :
    Integrable (Function.uncurry (jointPole e E g))
      ((volume.restrict e.dom).prod (volume.restrict (Ioi 0))) := by
  have u : Measurable (fun p : ℝ × ℝ => (e.path p.1 - ↑(E p.2))⁻¹) :=
    ((e.meas.comp measurable_fst).sub
      (Complex.continuous_ofReal.measurable.comp (ce.measurable.comp measurable_snd))).inv
  refine ((e.decay.norm.mul_prod hg.norm).mul_const (min (d-a) c)⁻¹).mono'
    (hg.aestronglyMeasurable.comp_snd.mul
      (e.decay.aestronglyMeasurable.comp_fst.mul u.aestronglyMeasurable)) ?_
  filter_upwards [Measure.quasiMeasurePreserving_fst.ae e.inside] with p hp
  have b := (one_div_le_one_div_of_le (lt_min (sub_pos.mpr ha) hc) (frame_gap hp (le p.2)))
  rw [one_div,one_div] at b
  simp only [Function.uncurry,jointPole,along,norm_mul,norm_inv]
  rw [← mul_assoc,mul_comm ‖g p.2‖]
  exact mul_le_mul_of_nonneg_left b (by positivity)

theorem line_mixture (e : Edge a c t) :
    IntegrableOn (along e (mixture E g)) e.dom ∧
    IntegrableOn (fun k => g k * line e (fun z => (z - ↑(E k))⁻¹)) (Ioi 0) ∧
    line e (mixture E g) =
      ∫ k in Ioi (0:ℝ), g k * line e (fun z => (z - ↑(E k))⁻¹) := by
  have i := integrable_jointPole ha hc ce le hg e
  have p (x : ℝ) : along e (mixture E g) x = ∫ k in Ioi (0:ℝ), jointPole e E g x k := by
    rw [along,mixture,← integral_const_mul]
    exact integral_congr_ae (Eventually.of_forall fun _ => mul_left_comm _ _ _)
  have q (k : ℝ) : g k * line e (fun z => (z - ↑(E k))⁻¹) =
      ∫ x in e.dom, jointPole e E g x k := by
    rw [line,← integral_const_mul]
    rfl
  refine ⟨?_,?_,?_⟩
  · rw [funext p]
    exact i.integral_prod_left
  · simp_rw [q]
    exact i.integral_prod_right
  · rw [line,funext p]
    simp_rw [q]
    exact integral_integral_swap i

include ht

theorem phase_continuum :
    Good a c t (fun z => ∫ k in Ioi (0:ℝ), g k * (z - ↑(E k))⁻¹) ∧
    phaseIntegral (fun z => ∫ k in Ioi (0:ℝ), g k * (z - ↑(E k))⁻¹) a c t =
      ∫ k in Ioi (0:ℝ), g k * weight t ↑(E k) := by
  have p := line_mixture (t := t) ha hc ce le hg
  refine ⟨fun e => (p e).1,?_⟩
  change phaseIntegral (mixture E g) a c t = _
  let L : Edge a c t := horizontal a ht (-c) (by rw [abs_neg,abs_of_pos hc])
  let H := horizontal a ht c (abs_of_pos hc)
  let V := upright a c t
  have q (k : ℝ) : weight t ↑(E k) = phaseIntegral (fun z => (z - ↑(E k))⁻¹) a c t :=
    (phase_pole (w := ↑(E k)) (ha.trans_le (le k)) (by simpa using hc) ht).symm
  rw [split_phase hc ht,(p L).2.2,(p H).2.2,(p V).2.2,← integral_const_mul I,
    ← integral_sub (p L).2.1 (p H).2.1,
    ← integral_sub (Integrable.sub' (p L).2.1 (p H).2.1) ((p V).2.1.const_mul I),← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with k
  rw [q,split_phase hc ht]
  dsimp only [L,H,V]
  ring

end Toda.Channel
