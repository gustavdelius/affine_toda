import ModeBounds

open Real Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T : ℕ}

def angle (T k : ℕ) : ℝ := (k:ℝ) * (2*π) / ((T:ℝ)+1)
def phase (t u : Time T) := ((t.val:ℝ)-u.val) * (2*π) / ((T:ℝ)+1)
def wave (k : ℕ) (t u : Time T) := cos (angle T k * ((t.val:ℝ) - u.val))
def mass (T k : ℕ) := 2 * sin (angle T k / 2)

theorem wave_eq (k : ℕ) (t u : Time T) : wave k t u = cos (k * phase t u) := by
  unfold wave angle phase
  congr 1
  ring

theorem telescoping (x : ℝ) (n : ℕ) :
    2 * sin (x/2) * (∑ k ∈ range n, cos (k*x)) =
      sin (n*x-x/2) - sin (-x/2) := by
  let f := fun k : ℕ => sin (k*x-x/2)
  have h (k : ℕ) : 2 * sin (x/2) * cos (k*x) = f (k+1) - f k := by
    dsimp [f,neg_div]
    rw [Nat.cast_add, Nat.cast_one, show ((k:ℝ)+1)*x-x/2 = k*x+x/2 by ring, sin_add, sin_sub]
    ring
  rw [mul_sum]
  simp_rw [h]
  rw [sum_range_sub]
  simp [f,neg_div]

theorem phase_pos (t u : Time T) (h : u < t) : 0 < sin (phase t u / 2) := by
  have hl : (u.val:ℝ) < t.val := by exact_mod_cast h
  have hu : (t.val:ℝ) < T+1 := by exact_mod_cast t.isLt
  apply sin_pos_of_pos_of_lt_pi
  · unfold phase
    have := sub_pos.mpr hl
    positivity
  · unfold phase
    rw [div_lt_iff₀ (by norm_num : (0:ℝ) < 2), div_lt_iff₀ (by positivity)]
    nlinarith [mul_lt_mul_of_pos_right (show (t.val:ℝ) - u.val < T+1 by
      linarith [Nat.cast_nonneg (α := ℝ) u.val]) pi_pos]

theorem wave_cancel (t u : Time T) (h : u < t) :
    (∑ k ∈ range (T+1), wave k t u) = 0 := by
  simp_rw [wave_eq]
  have he := telescoping (phase t u) (T+1)
  have hh : ((T+1:ℕ):ℝ) * phase t u - phase t u / 2 =
      -phase t u / 2 + ((t.val:ℤ)-u.val : ℤ) * (2*π) := by
    unfold phase
    push_cast
    field_simp
    ring
  rw [hh, neg_div, sin_add_int_mul_two_pi, sub_self] at he
  exact (mul_eq_zero.mp he).resolve_left (mul_pos two_pos (phase_pos t u h)).ne'

theorem orthogonal (t u : Time T) :
    (∑ k ∈ range (T+1), wave k t u) = if t = u then (T:ℝ)+1 else 0 := by
  rcases lt_trichotomy u t with h | h | h
  · rw [ite_eq_right h.ne', wave_cancel _ _ h]
  · subst t
    simp [wave]
  · rw [ite_eq_right h.ne, ← wave_cancel u t h]
    apply sum_congr rfl
    intro k _
    unfold wave
    rw [← cos_neg, ← mul_neg, neg_sub]

theorem next_wave (k : ℕ) (t u : Time T) (b : ℝ) :
    cos (angle T k * (((t+1).val:ℝ)-u.val) + b) =
    cos (angle T k * ((t.val:ℝ)-u.val) + angle T k + b) := by
  rcases (Fin.le_last t).eq_or_lt with h | h
  · subst t
    rw [Fin.last_add_one, Fin.val_zero, Fin.val_last,
      show angle T k * ((0:ℕ) - (u.val:ℝ)) + b =
        angle T k * ((T:ℝ)-u.val) + angle T k + b - k * (2*π) by
          unfold angle; push_cast; field_simp; ring, cos_sub_nat_mul_two_pi]
  · rw [Fin.val_add_one_of_lt h, Nat.cast_add, Nat.cast_one]
    congr 1
    ring

theorem wave_equation (k : ℕ) (t u : Time T) :
    wave k (t+1) u + wave k (t-1) u = (2 - (mass T k)^2) * wave k t u := by
  have h := next_wave k (t-1) u (-angle T k)
  rw [sub_add_cancel, add_neg_cancel_right] at h
  have h' := next_wave k t u 0
  rw [add_zero, add_zero] at h'
  have hc : 2 - (mass T k)^2 = 2 * cos (angle T k) := by
    unfold mass
    conv_rhs => rw [show angle T k = 2*(angle T k/2) by ring, cos_two_mul]
    nlinarith [sin_sq_add_cos_sq (angle T k/2)]
  rw [wave, wave, wave, h', ← h, hc, cos_add, cos_add, cos_neg, sin_neg]
  ring

end Toda.Cylinder.Mode
