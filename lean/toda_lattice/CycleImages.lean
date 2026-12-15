import CycleMode
import ImageLimit
open Real Toda.NN Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {W : ℕ}

theorem images_pow {a w : ℝ} (ha : 0 < a) {N h : ℕ} (hn : (N:ℝ)*a = 1)
    (hh : h ≤ N) :
    images (w/a) (h*a) = (exp (-w)^(N-h) + exp (-w)^(N+h))/(1-exp (-w)^N) := by
  have he (k : ℕ) : exp (-w)^k = exp (-(w/a * (k*a))) := by
    rw [← exp_nat_mul]
    congr 1
    field_simp
  rw [images,he,he,he,Nat.cast_sub hh,Nat.cast_add,sub_mul,add_mul,hn]
  rw [mul_one]

theorem cycle_diff {r : ℝ} (hr : 0 < r) (hu : r < 1) {N : ℕ} (hp : 0 < N)
    (h : ℕ) :
    cycleValue r N h - r^h/(r⁻¹-r) =
      ((r^(N-h)+r^(N+h))/(1-r^N)) / (r⁻¹-r) := by
  have hd := (sub_pos.mpr (pow_lt_one₀ hr.le hu hp.ne')).ne'
  rw [cycleValue,pow_add,div_mul_eq_div_div,← sub_div]
  congr 1
  field_simp
  ring

theorem dispersion_angle (m : Mesh 1 L) (j : Fin (m.W+1)) :
    frequency L j.val * m.a = theta j := by
  have he (x w a y : ℝ) (hy : w*a = y) (ha : 0 < a) : x/y*a = x/w := by
    subst y
    rw [div_mul_eq_div_div,div_mul_cancel₀ _ ha.ne']
  exact he (coord j * π) (width m.W) m.a L m.space m.pos

theorem mode_value (m : Mesh 1 L) (j i : Fin (m.W+1)) :
    sin (frequency L j.val * (coord i * m.a)) = mode j (0,i) := by
  rw [mul_left_comm,dispersion_angle m]; rfl

theorem stiff_eq (j : Fin (W+1)) : (decay j)⁻¹-decay j = 2*sinh (rate j) := by
  rw [decay,← exp_neg,neg_neg,sinh_eq]
  ring

theorem one_image (m : Mesh 1 L) (x y : Fin (m.W+1)) (h : ℕ) (hh : h ≤ m.T+1)
    (j : Fin (m.W+1)) :
    latticeImage m (h*m.a) (coord x * m.a) (coord y * m.a) j.val =
    2 / width m.W * (mode j (0,y) *
      ((cycleValue (decay j) (m.T+1) h - decay j ^ h / ((decay j)⁻¹-decay j)) *
        mode j (0,x))) := by
  have hn : (↑(m.T+1:ℕ):ℝ)*m.a = 1 := by rw [Nat.cast_succ,m.time]
  rw [cycle_diff (decay_pos j) (decay_lt j) (Nat.succ_pos m.T),
    latticeImage,dite_eq_left j.isLt]
  dsimp only
  rw [waveImage,mode_value m,mode_value m,images_pow m.pos hn hh,stiff_eq]
  have he : L*(sinh (rate j) / m.a) = width m.W * sinh (rate j) := by
    rw [← mul_div_assoc,div_eq_iff m.pos.ne',mul_right_comm (width m.W)]
    exact congrArg (fun z => z * sinh (rate j)) m.space.symm
  rw [he,decay]
  have alg (x y w s z : ℝ) : x * y / (w * s) * z =
      2 / w * (y * (z / (2 * s) * x)) := by ring
  exact alg _ _ _ _ _

end Toda.Cylinder.Sine
