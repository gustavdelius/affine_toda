import Walk
import SliceEnergy
import ContinuumMode

open Matrix Real Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ}

def theta (j : Fin (W+1)) := coord j * π / width W
def gap (j : Fin (W+1)) := 2 * sin (theta j / 2)
def mode (j : Fin (W+1)) (p : Site 0 W) := sin (coord p.2 * theta j)

theorem theta_range (j : Fin (W+1)) : 0 < theta j ∧ theta j < π := by
  have h : 0 < width W := by unfold width; positivity
  exact ⟨div_pos (mul_pos (coord_pos j) pi_pos) h,
    (div_lt_iff₀ h).mpr (by rw [mul_comm π]; exact mul_lt_mul_of_pos_right (coord_lt j) pi_pos)⟩

theorem gap_pos (j : Fin (W+1)) : 0 < gap j := by
  obtain ⟨hl,hh⟩ := theta_range j
  exact mul_pos two_pos (sin_pos_of_pos_of_lt_pi (by linarith) (by linarith))

theorem simple : StrictMono (fun j : Fin (W+1) => gap j ^ 2) := by
  intro i j hij
  have h : theta i < theta j := by
    unfold theta coord width
    have h' : (i.val : ℝ) < j.val := by exact_mod_cast hij
    gcongr
  have hs := sin_lt_sin_of_lt_of_le_pi_div_two
    (show -(π/2) ≤ theta i / 2 by linarith [(theta_range i).1, pi_pos])
    (show theta j / 2 ≤ π/2 by linarith [(theta_range j).2]) (by linarith)
  exact pow_lt_pow_left₀ (mul_lt_mul_of_pos_left hs two_pos) (gap_pos i).le (by decide)

theorem mode_left (j i : Fin (W+1)) (t : Time 0) :
    leftValue (mode j) t i = sin (coord i * theta j - theta j) := by
  cases i using Fin.cases with
  | zero => simp [leftValue,coord]
  | succ k =>
    simp only [leftValue,Fin.cases_succ,mode,coord,Fin.val_succ,Fin.val_castSucc,Nat.cast_add,
      Nat.cast_one]
    congr 1
    ring

theorem mode_right (j i : Fin (W+1)) (t : Time 0) :
    rightValue (mode j) t i = sin (coord i * theta j + theta j) := by
  cases i using Fin.lastCases with
  | last =>
    have hw : 0 < width W := by unfold width; positivity
    rw [← add_one_mul, show coord (Fin.last W) + 1 = width W by
      simp [coord,width]; ring, theta, mul_div_cancel₀ _ hw.ne']
    simpa [rightValue,coord] using (sin_nat_mul_pi (j.val+1)).symm
  | cast k =>
    simp [rightValue,mode,coord]
    congr 1
    ring

theorem eigen (j : Fin (W+1)) :
    laplacian 0 W *ᵥ mode j = gap j ^ 2 • mode j := by
  funext ⟨t,i⟩
  rw [laplacian_at,mode_left,mode_right,sin_sub,sin_add,Pi.smul_apply,smul_eq_mul]
  have hc : cos (theta j) = 1 - 2 * sin (theta j/2)^2 := by
    have h := cos_two_mul' (theta j/2)
    rw [mul_div_cancel₀ _ two_ne_zero] at h
    linarith [sin_sq_add_cos_sq (theta j/2)]
  simp only [mode,gap,hc]
  ring

theorem mode_ne (j : Fin (W+1)) : mode j ≠ 0 := by
  intro h
  have hz : sin (theta j) = 0 := by simpa [mode,coord] using congrFun h (0,0)
  exact (sin_pos_of_pos_of_lt_pi (theta_range j).1 (theta_range j).2).ne' hz

theorem orthogonal {i j : Fin (W+1)} (h : i ≠ j) : mode i ⬝ᵥ mode j = 0 := by
  have ht : (laplacian 0 W)ᵀ = laplacian 0 W := by simp [laplacian]
  have hv := dotProduct_mulVec (mode i) (laplacian 0 W) (mode j)
  rw [← ht,vecMul_transpose,ht,eigen,eigen,smul_dotProduct,dotProduct_smul,smul_eq_mul,
    smul_eq_mul] at hv
  exact (mul_eq_mul_right_iff.mp hv).resolve_left (simple.injective.ne h.symm)

end Toda.Cylinder.Sine
