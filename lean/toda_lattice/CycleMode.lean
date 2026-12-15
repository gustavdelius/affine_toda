import SineRates
open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {T : ℕ}

def cycleValue (r : ℝ) (N h : ℕ) :=
  (r^h + r^(N-h)) / ((1-r^N)*(r⁻¹-r))

theorem cycle_flip (r : ℝ) {N h : ℕ} (hh : h ≤ N) :
    cycleValue r N (N-h) = cycleValue r N h := by
  rw [cycleValue,cycleValue,Nat.sub_sub_self hh,add_comm]

theorem cycle_step {r : ℝ} (hr : 0 < r) {N h : ℕ} (hl : 0 < h) (hu : h < N) :
    (r⁻¹+r) * cycleValue r N h -
      (cycleValue r N (h+1) + cycleValue r N (h-1)) = 0 := by
  unfold cycleValue
  rw [← add_div,← mul_div_assoc,← sub_div]
  have he : r^h = r^(h-1)*r := by rw [← pow_succ,Nat.sub_add_cancel hl]
  have hf : r^(N-h) = r^(N-(h+1))*r := by rw [← pow_succ,show N-(h+1)+1=N-h by omega]
  rw [show N-(h-1)=N-h+1 by omega,pow_succ r h,pow_succ r (N-h),he,hf]
  refine (congrArg (fun z : ℝ => z / ((1-r^N)*(r⁻¹-r))) ?_).trans (zero_div _)
  field_simp
  ring

theorem cycle_seam {r : ℝ} (hr : 0 < r) (hu : r < 1) (T : ℕ) :
    (r⁻¹+r) * cycleValue r (T+1) 0 -
      (cycleValue r (T+1) 1 + cycleValue r (T+1) T) = 1 := by
  have hd := (sub_pos.mpr (pow_lt_one₀ hr.le hu (Nat.succ_ne_zero T))).ne'
  have he := (sub_pos.mpr (hu.trans (one_lt_inv₀ hr |>.mpr hu))).ne'
  have hf : cycleValue r (T+1) T = cycleValue r (T+1) 1 := by
    simpa using cycle_flip r (show 1 ≤ T+1 by omega)
  rw [hf,cycleValue,cycleValue,pow_zero,Nat.sub_zero,Nat.add_sub_cancel,pow_one,← add_div,
    ← mul_div_assoc,← sub_div,div_eq_iff (mul_ne_zero hd he),pow_succ]
  field_simp
  ring

def timeKernel (r : ℝ) (t : Time T) := cycleValue r (T+1) t.val

theorem cycle_equation {r : ℝ} (hr : 0 < r) (hu : r < 1) (t : Time T) :
    (r⁻¹+r)*timeKernel r t - (timeKernel r (t+1)+timeKernel r (t-1)) =
      if t = 0 then 1 else 0 := by
  have hn : timeKernel r (t+1) = cycleValue r (T+1) (t.val+1) := by
    rcases (Fin.le_last t).eq_or_lt with h|h
    · subst t
      rw [Fin.last_add_one,timeKernel,Fin.val_zero,Fin.val_last]
      simpa using (cycle_flip r (show 0 ≤ T+1 by omega)).symm
    rw [timeKernel,Fin.val_add_one_of_lt h]
  rw [hn]
  by_cases ht : t = 0
  · subst t
    have he : (0:Time T)-1 = Fin.last T := sub_eq_iff_eq_add.mpr (Fin.last_add_one T).symm
    rw [ite_eq_left rfl,he,timeKernel,timeKernel,Fin.val_zero,Fin.val_last]
    exact cycle_seam hr hu T
  rw [ite_eq_right ht,timeKernel,timeKernel,Fin.val_sub_one_of_ne_zero ht]
  exact cycle_step hr (Nat.pos_of_ne_zero (fun h => ht (Fin.ext h))) t.isLt

end Toda.Cylinder.Sine
