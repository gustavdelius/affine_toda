import GreenLog

open Real Filter Topology Toda.NN Toda.NN.Grid
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

def freq (P : ℝ) (k : ℕ) := k*(2*π)/P
def dispersion (w t : ℝ) := 2 * arsinh (sin (w*t/2))

theorem dispersion_deriv (w : ℝ) : HasDerivAt (dispersion w) w 0 := by
  have h := (((((hasDerivAt_id' (0:ℝ)).const_mul w).div_const 2).sin).arsinh).const_mul 2
  simpa [smul_eq_mul, show 2*(w/2) = w by ring] using! h

theorem dispersion_limits (w : ℝ) :
    Tendsto (fun a => dispersion w a / a) (𝓝[>] 0) (𝓝 w) ∧
    Tendsto (fun a => sinh (dispersion w a) / a) (𝓝[>] 0) (𝓝 w) := by
  have h0 : dispersion w 0 = 0 := by simp [dispersion]
  constructor
  · simpa [h0, smul_eq_mul, div_eq_inv_mul] using (dispersion_deriv w).tendsto_slope_zero_right
  · simpa [h0, smul_eq_mul, div_eq_inv_mul] using (dispersion_deriv w).sinh.tendsto_slope_zero_right

variable {T W k : ℕ} {P L a : ℝ}

theorem angle_scaled (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (k : ℕ) :
    angle T k = freq P k * a := by
  rw [angle, freq, ← ht]
  field_simp

theorem eta_scaled (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (k : ℕ) :
    eta (mass T k) = dispersion (freq P k) a := by
  rw [eta, mass, angle_scaled ha ht, dispersion, mul_div_cancel_left₀ _ (by norm_num : (2:ℝ) ≠ 0)]

theorem cos_circle (hp : 0 < P) (x y : ℝ) (k : ℕ) :
    cos (freq P k * dist (x : AddCircle P) (y : AddCircle P)) =
      cos (freq P k * (x-y)) := by
  rw [dist_eq_norm, ← AddCircle.coe_sub, AddCircle.norm_eq]
  let m := round (P⁻¹*(x-y))
  have h : 0 ≤ freq P k := by unfold freq; positivity
  rw [← abs_of_nonneg h, ← abs_mul, cos_abs]
  rw [show freq P k * (x-y-(m:ℝ)*P) =
      freq P k * (x-y) - ((k:ℤ)*m:ℤ)*(2*π) by
        unfold freq; push_cast; field_simp,
      cos_sub_int_mul_two_pi, abs_of_nonneg h]

theorem wave_scaled (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (k : ℕ) (x y : Site T W) :
    wave k x.1 y.1 = cos (freq P k * dist (center P a x).1 (center P a y).1) := by
  have hp : 0 < P := by rw [← ht]; positivity
  simp only [center, cos_circle hp, wave, angle_scaled ha ht]
  congr 1
  ring

def spatial (L w d c x y : ℝ) :=
  sinh (d * min x y) * sinh (d * (L - max x y)) / (c * sinh (d * L)) / w

theorem amplitude_scaled (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (x y : Site T W) (hk : 0 < k) (hu : k ≤ (T+1)/2) :
    amplitude x y k =
      spatial L P (dispersion (freq P k) a / a) (sinh (dispersion (freq P k) a) / a)
        (center P a x).2 (center P a y).2 := by
  rw [amplitude, massive_mode (mass_pos hk hu), ansatz, mul_one, eta_scaled ha ht]
  let d := dispersion (freq P k) a
  have he (z : Site T W) : (center P a z).2 = coord z.2 * a := rfl
  rw [spatial, he, he, ← min_mul_of_nonneg _ _ ha.le, ← max_mul_of_nonneg _ _ ha.le]
  rw [← hw, ← sub_mul]
  rw [show (W:ℝ)+2 = width W from rfl]
  simp only [div_mul_eq_mul_div]
  rw [← ht]
  field_simp

end Toda.Cylinder.Mode
