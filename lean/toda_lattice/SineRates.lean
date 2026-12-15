import SineModes
open Real Filter Topology Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {a L : ℝ}

def rate (j : Fin (W+1)) := eta (gap j)
def decay (j : Fin (W+1)) := exp (-rate j)

theorem decay_pos (j : Fin (W+1)) : 0 < decay j := exp_pos _
theorem decay_lt (j : Fin (W+1)) : decay j < 1 :=
  exp_lt_one_iff.mpr (neg_neg_of_pos (eta_pos (gap_pos j)))

theorem roots (j : Fin (W+1)) : 2 + gap j ^ 2 = (decay j)⁻¹ + decay j := by
  rw [eta_cosh,cosh_eq,decay,rate,← exp_neg,neg_neg]
  ring

theorem log_lower {x : ℝ} (hx : 0 < x) : 1 - x⁻¹ ≤ log x := by
  have h := log_le_sub_one_of_pos (inv_pos.mpr hx)
  rw [log_inv] at h
  linarith

theorem arsinh_lower {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1) : x ≤ 2 * arsinh x := by
  have h : 1 ≤ √(1+x^2) := by
    rw [Real.le_sqrt (by norm_num) (by positivity)]
    nlinarith
  have ha : x ≤ 2 * (1 - (x+1)⁻¹) := by
    field_simp
    nlinarith
  refine ha.trans (mul_le_mul_of_nonneg_left ?_ two_pos.le)
  exact (log_lower (by positivity : 0 < x+1)).trans (log_le_log (by positivity)
    (add_le_add_right h x))

theorem bounds (j : Fin (W+1)) :
    coord j / width W ≤ rate j ∧ rate j ≤ theta j := by
  obtain ⟨h,h'⟩ := theta_range j
  have hp : 0 ≤ theta j / 2 := by linarith
  have hu : theta j / 2 ≤ π/2 := by linarith
  have hs := mul_le_sin hp hu
  have hz : 0 ≤ sin (theta j/2) := le_trans (by positivity) hs
  rw [rate,eta,gap,mul_div_cancel_left₀ _ two_ne_zero]
  constructor
  · have he : coord j / width W = 2 / π * (theta j / 2) := by
      unfold theta
      field_simp
    rw [he]
    exact hs.trans (arsinh_lower hz (sin_le_one _))
  · have hb := self_le_sinh_iff.mpr (arsinh_nonneg_iff.mpr hz)
    rw [sinh_arsinh] at hb
    linarith [sin_le hp]

theorem scaled (ha : 0 < a) (hw : width W * a = L) (j : Fin (W+1)) :
    coord j / L * a ≤ rate j ∧ rate j ≤ coord j * π / L * a := by
  have hw' : 0 < width W := by unfold width; positivity
  rw [← hw,show coord j / (width W*a) * a = coord j / width W by field_simp,
    show coord j * π / (width W*a) * a = theta j by unfold theta; field_simp]
  exact bounds j

theorem rate_limit {w : ℕ → ℕ} {d : ℕ → ℝ} (hd : ∀ i, 0 < d i)
    (hw : ∀ i, width (w i) * d i = L) (h0 : Tendsto d atTop (𝓝 0))
    (j : ∀ i, Fin (w i+1)) (k : ℝ) (hk : ∀ i, coord (j i) = k) :
    Tendsto (fun i => rate (j i) / d i) atTop (𝓝 (k * π / L)) := by
  have he (i) : rate (j i) = dispersion (k * π / L) (d i) := by
    have hi := hd i
    have hw' : 0 < width (w i) := by unfold width; positivity
    rw [rate,eta,gap,mul_div_cancel_left₀ _ two_ne_zero,theta,hk,dispersion,← hw i,
      show k * π / (width (w i)*d i) * d i = k * π / width (w i) by field_simp]
  simp_rw [he]
  have h : Tendsto d atTop (𝓝[>] 0) := tendsto_nhdsWithin_iff.mpr ⟨h0,Eventually.of_forall hd⟩
  exact (dispersion_limits _).1.comp h

end Toda.Cylinder.Sine
