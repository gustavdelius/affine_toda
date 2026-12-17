import Resolvent
import Mathlib.Analysis.SpecialFunctions.Arsinh

open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {W : ℕ} {s r : ℝ}

theorem coord_pos (i : Fin (W+1)) : 0 < coord i := by unfold coord; positivity

theorem coord_lt (i : Fin (W+1)) : coord i < width W := by
  have he : (i.val:ℝ) < W+1 := by exact_mod_cast i.isLt
  unfold coord width
  linarith

def ansatz (u : ℝ → ℝ) (N x y : ℝ) :=
  u (min x y) * u (N - max x y) / (u 1 * u N)

theorem kernel_formula (hr : 0 ≤ r) (u : ℝ → ℝ)
    (h0 : u 0 = 0) (h1 : u 1 ≠ 0) (hN : u (width W) ≠ 0)
    (hrec : ∀ x, (2+r)*u x - u (x-1) - u (x+1) = 0)
    (wr : ∀ x y, u (x+1) * u y - u x * u (y-1) = u 1 * u (x+y))
    (i j : Fin (W+1)) :
    kernel r i j = ansatz u (width W) (coord i) (coord j) := by
  apply kernel_unique hr j (fun x => ansatz u (width W) x (coord j))
  · simp [ansatz, min_eq_left (coord_pos j).le, h0]
  · simp [ansatz, max_eq_left (coord_lt j).le, h0]
  intro k
  unfold ansatz
  rcases lt_trichotomy k j with h | h | h
  · have hle : coord k + 1 ≤ coord j := by
      unfold coord
      exact add_le_add_left (by exact_mod_cast h : (k.val:ℝ)+1 ≤ j.val) _
    rw [ite_eq_right h.ne, min_eq_left (by linarith : coord k ≤ coord j),
      max_eq_right (by linarith : coord k ≤ coord j),
      min_eq_left (by linarith : coord k-1 ≤ coord j), max_eq_right (by linarith : coord k-1 ≤ coord j),
      min_eq_left hle, max_eq_right hle]
    field_simp
    linear_combination u (width W - coord j) * hrec (coord k)
  · subst k
    simp only [ite_true, min_self, max_self, min_eq_left (by linarith : coord j-1 ≤ coord j),
      max_eq_right (by linarith : coord j-1 ≤ coord j), min_eq_right (by linarith : coord j ≤ coord j+1),
      max_eq_left (by linarith : coord j ≤ coord j+1)]
    rw [show width W - (coord j + 1) = width W - coord j - 1 by ring]
    have he := wr (coord j) (width W - coord j)
    rw [add_sub_cancel] at he
    field_simp
    linear_combination u (width W - coord j) * hrec (coord j) + he
  · have hle : coord j ≤ coord k - 1 := by
      unfold coord
      rw [add_sub_cancel_right]
      exact_mod_cast h
    rw [ite_eq_right h.ne', min_eq_right (by linarith : coord j ≤ coord k),
      max_eq_left (by linarith : coord j ≤ coord k), min_eq_right hle, max_eq_left hle,
      min_eq_right (by linarith : coord j ≤ coord k+1), max_eq_left (by linarith : coord j ≤ coord k+1)]
    rw [show width W - (coord k + 1) = width W - coord k - 1 by ring,
        show width W - (coord k - 1) = width W - coord k + 1 by ring]
    field_simp
    linear_combination u (coord j) * hrec (width W - coord k)

theorem zero_mode (i j : Fin (W+1)) :
    kernel 0 i j = min (coord i) (coord j) * (width W - max (coord i) (coord j)) / width W := by
  have hW : 0 < width W := by unfold width; positivity
  simpa [ansatz] using kernel_formula (r := 0) le_rfl id rfl one_ne_zero hW.ne'
    (fun x => by simp; ring) (fun x y => by simp; ring) i j

def eta (s : ℝ) := 2 * arsinh (s/2)

theorem eta_pos (hs : 0 < s) : 0 < eta s :=
  mul_pos two_pos (arsinh_pos_iff.mpr (half_pos hs))

theorem eta_cosh (s : ℝ) : 2 + s^2 = 2 * cosh (eta s) := by
  rw [eta, cosh_two_mul, cosh_arsinh, sinh_arsinh, Real.sq_sqrt (by positivity)]
  ring

theorem massive_mode (hs : 0 < s) (i j : Fin (W+1)) :
    kernel (s^2) i j = ansatz (fun x => sinh (eta s*x)) (width W) (coord i) (coord j) := by
  have h := eta_pos hs
  have hw : 0 < width W := by unfold width; positivity
  apply kernel_formula (W := W) (sq_nonneg s) (fun x => sinh (eta s*x)) (by simp)
    (sinh_pos_iff.mpr (by positivity)).ne' (sinh_pos_iff.mpr (by positivity)).ne'
  · intro x
    rw [eta_cosh, mul_add, mul_sub, mul_one, sinh_sub, sinh_add]
    ring
  · intro x y
    rw [mul_add, mul_sub, mul_one, mul_add, sinh_add, sinh_sub, sinh_add (eta s * x) (eta s * y)]
    ring

end Toda.Cylinder.Mode
