import SineBasis
open Finset Real Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ}

theorem sine_norm (j : Fin (W+1)) : ∑ i, (mode j (0,i))^2 = width W / 2 := by
  have h := wave_cancel j.succ 0 (Fin.succ_pos j)
  rw [sum_range_succ'] at h
  have he (i : Fin (W+1)) :
      wave (i.val+1) j.succ 0 = 1 - 2 * (mode j (0,i))^2 := by
    rw [wave,mode,← cos_two_mul_eq_one_sub]
    congr 1
    simp only [theta,angle,coord,width,Fin.val_zero,Fin.val_succ,Nat.cast_succ,Nat.cast_zero]
    ring
  rw [← Fin.sum_univ_eq_sum_range] at h
  simp_rw [he] at h
  rw [sum_sub_distrib,← mul_sum,sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul,
    show wave 0 j.succ 0 = 1 by simp [wave,angle],Nat.cast_succ] at h
  unfold width
  linarith

theorem mode_symm (j i : Fin (W+1)) : mode j (0,i) = mode i (0,j) := by
  simp only [mode,theta]
  congr 1
  ring

theorem resolution (i l : Fin (W+1)) :
    ∑ j, mode j (0,i) * mode j (0,l) = if i = l then width W/2 else 0 := by
  simp_rw [fun j => mode_symm j i,fun j => mode_symm j l]
  by_cases h : i = l
  · subst l
    rw [ite_eq_left rfl]
    simpa only [sq] using sine_norm i
  · have he := orthogonal h
    rw [ite_eq_right h]
    simpa [dotProduct,Fintype.sum_prod_type,Time] using he

theorem column_norm {R : Type} [Fintype R] [DecidableEq R] (j : Index W R) :
    ‖column j‖^2 = width W/2 := by
  rw [PiLp.norm_sq_eq_of_L2]
  simpa [Fintype.sum_prod_type,column,Time,Real.norm_eq_abs,sq_abs] using
    (sine_norm j.1)

end Toda.Cylinder.Sine
