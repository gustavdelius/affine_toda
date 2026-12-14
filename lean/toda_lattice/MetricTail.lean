import SpaceTail

open Finset Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ} {a : ℝ}

theorem circle_chord {P : ℝ} (hp : 0 < P) (x y : ℝ) :
    dist (x : AddCircle P) (y : AddCircle P) ≤
      P / 2 * |sin (π * ((x-y)/P))| := by
  let n := round (P⁻¹*(x-y))
  let u := P⁻¹*(x-y)-(n:ℝ)
  have hu : |u| ≤ 1/2 := abs_sub_round (P⁻¹*(x-y))
  have hs : |sin (π*u)| = |sin (π*((x-y)/P))| := by
    rw [show π*u = π*((x-y)/P) - n*π by unfold u; ring,
      sin_sub_int_mul_pi, abs_mul, abs_zpow, abs_neg, abs_one, one_zpow, one_mul]
  rw [dist_eq_norm, ← AddCircle.coe_sub, AddCircle.norm_eq' P hp, ← hs]
  have he := mul_abs_le_abs_sin (x := π*u) (by
    rw [abs_mul, abs_of_pos pi_pos]
    linarith [mul_le_mul_of_nonneg_left hu pi_pos.le])
  rw [abs_mul, abs_of_pos pi_pos, show 2 / π * (π * |u|) = 2 * |u| by field_simp] at he
  change P * |u| ≤ _
  linarith [mul_le_mul_of_nonneg_left he hp.le]

theorem distance_bound (ha : 0 < a) (x y : Site T W) :
    periodicDist a x y ≤ ((T:ℝ)+1)*a / 2 * |sin (phase x.1 y.1/2)| +
      a * |coord x.2 - coord y.2| := by
  have ht := circle_chord (show 0 < ((T:ℝ)+1)*a by positivity)
    ((x.1.val:ℝ)*a) ((y.1.val:ℝ)*a)
  rw [show π * ((x.1.val*a-y.1.val*a)/(((T:ℝ)+1)*a)) = phase x.1 y.1/2 by
    unfold phase; field_simp] at ht
  rw [periodicDist, WithLp.prod_dist_eq_of_L2]
  change √(dist (timeCoord a x.1) (timeCoord a y.1)^2 +
    dist (coord x.2 * a) (coord y.2 * a)^2) ≤ _
  rw [Real.dist_eq, ← sub_mul, abs_mul, abs_of_pos ha, mul_comm a]
  refine le_trans ?_ (add_le_add_left ht _)
  apply Real.sqrt_le_iff.mpr
  have he : 0 ≤ dist (timeCoord a x.1) (timeCoord a y.1) * (|coord x.2 - coord y.2| * a) := by positivity
  unfold timeCoord at *
  exact ⟨by positivity, by nlinarith⟩

theorem metric_tail (ha : 0 < a) (x y : Site T W) {l m : ℕ} (hl : 0 < l) (hlm : l < m)
    (hu : m ≤ (T+1)/2+1) :
    periodicDist a x y * |∑ k ∈ Ico l m, term k y x / ((T:ℝ)+1)| ≤
      2 * (((T:ℝ)+1)*a) / l := by
  have ht := mul_le_mul_of_nonneg_left (time_tail x y hl hlm hu)
    (by positivity : 0 ≤ ((T:ℝ)+1)*a / 2)
  have hs := mul_le_mul_of_nonneg_left (space_tail x y hl hlm hu) ha.le
  refine (mul_le_mul_of_nonneg_right (distance_bound ha x y) (abs_nonneg _)).trans ?_
  rw [add_mul, mul_assoc, mul_assoc a]
  refine (add_le_add ht hs).trans ?_
  field_simp
  linarith

end Toda.Cylinder.Mode
