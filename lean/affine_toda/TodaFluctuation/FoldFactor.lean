module

public import TodaClassical.Hirota
public import Mathlib.Analysis.Analytic.Order
public import Mathlib.Analysis.Analytic.Constructions

/-! Fold the two cyclic transmission factors. The order is computed
in the dimensionless variable z = κ / m_b. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Real Toda.Classical

def single (A B : ℝ) (z : ℂ) :=
  (z - cos (A-B)) / (z - cos (A+B))

def transmission (A B : ℝ) (z : ℂ) :=
  ((z - cos (A-B)) * (z + cos (A+B))) / ((z - cos (A+B)) * (z + cos (A-B)))

def factor (s z : ℂ) := (z-s)/(z+s)

theorem product (A B : ℝ) (z : ℂ) :
    single A B z * single (π-A) B z = transmission A B z := by
  rw [single, single, transmission, div_mul_div_comm,
    show π-A-B = π-(A+B) by ring, show π-A+B = π-(A-B) by ring,
    cos_pi_sub, cos_pi_sub, Complex.ofReal_neg, Complex.ofReal_neg, sub_neg_eq_add,
    sub_neg_eq_add]

theorem last (A : ℝ) : transmission A (π/2) = factor (sin A) ^ 2 := by
  funext z
  simp only [transmission, cos_sub_pi_div_two, cos_add_pi_div_two, Complex.ofReal_neg,
    sub_neg_eq_add, ← sub_eq_add_neg, Pi.pow_apply, factor, sq, div_mul_div_comm]

theorem factor_deriv {s : ℂ} (hs : s ≠ 0) : HasDerivAt (factor s) (2*s)⁻¹ s := by
  refine (((hasDerivAt_id' s).sub_const s).fun_div ((hasDerivAt_id' s).add_const s)
    (by simpa [two_mul] using mul_ne_zero (two_ne_zero : (2:ℂ) ≠ 0) hs)).congr_deriv ?_
  simp only [sub_self, zero_mul, sub_zero, one_mul]
  rw [← two_mul]
  field_simp

theorem double_order {A : ℝ} (ha : 0 < A) (hb : A < π/2) :
    analyticOrderAt (transmission A (π/2)) (sin A : ℂ) = 2 := by
  have hn : (sin A:ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (sin_pos_of_pos_of_lt_pi ha (by linarith)).ne'
  have hf : AnalyticAt ℂ (factor (sin A)) (sin A : ℂ) :=
    (analyticAt_id.sub analyticAt_const).div (analyticAt_id.add analyticAt_const)
      (show (sin A:ℂ) + sin A ≠ 0 by rw [← two_mul]; exact mul_ne_zero two_ne_zero hn)
  have hz := hf.analyticOrderAt_eq_one_of_zero_deriv_ne_zero (by simp [factor])
    (by rw [(factor_deriv hn).deriv]; exact inv_ne_zero (mul_ne_zero two_ne_zero hn))
  rw [last, analyticOrderAt_pow hf, hz]
  norm_num

def theta (n a : ℕ) := π * (a:ℝ) / (2*n)
def mass (m : ℝ) (n a : ℕ) := 2*m*sin (theta n a)

theorem physical {n a : ℕ} [NeZero (2*n)] (ha : a ≤ n) :
    angle (a : ZMod (2*n)) = theta n a := by
  have hn : 0 < 2*n := NeZero.pos _
  rw [angle, ZMod.val_natCast_of_lt (by omega)]
  unfold theta
  push_cast
  rfl

theorem half {n : ℕ} (hn : 0 < n) : theta n n = π/2 := by
  unfold theta
  have h : (n:ℝ) ≠ 0 := by positivity
  field_simp

theorem angle_lt {n a b : ℕ} (hn : 0 < n) (h : a < b) : theta n a < theta n b :=
  div_lt_div_of_pos_right (mul_lt_mul_of_pos_left (by exact_mod_cast h) pi_pos) (by positivity)

theorem bounds {n a : ℕ} (ha : 0 < a) (h : a < n) : 0 < theta n a ∧ theta n a < π/2 := by
  have hn : 0 < n := by omega
  exact ⟨by unfold theta; positivity, (angle_lt hn h).trans_eq (half hn)⟩

theorem threshold {n a : ℕ} (h : a < n) (m : ℝ) :
    mass m n n * sin (theta n a) = mass m n a ∧
    mass m n n ^ 2 - mass m n a ^ 2 = mass m n (n-a) ^ 2 := by
  have hn : 0 < n := by omega
  have e : theta n (n-a) = π/2 - theta n a := by
    rw [← half hn]
    unfold theta
    rw [Nat.cast_sub h.le, mul_sub, sub_div]
  simp only [mass, e, sin_pi_div_two_sub, half hn, sin_pi_div_two, mul_one, true_and]
  linear_combination -(2*m)^2 * sin_sq_add_cos_sq (theta n a)

theorem below {n a b : ℕ} {m : ℝ} (hm : 0 < m) (hb : 0 < b) (h : b < n-a) :
    mass m n b ^ 2 < mass m n (n-a) ^ 2 := by
  have hn : 0 < n := by omega
  have q : theta n (n-a) ≤ π / 2 := by
    rcases lt_or_eq_of_le (Nat.sub_le n a) with w|w
    · exact ((angle_lt hn w).trans_eq (half hn)).le
    · rw [w, half hn]
  have h₁ := angle_lt hn h
  have h₂ := (bounds hb (show b < n by omega)).1
  have h₃ := strictMonoOn_sin (show theta n b ∈ Set.Icc (-(π/2)) (π/2) from
    ⟨by linarith, by linarith⟩) ⟨by linarith, q⟩ h₁
  have h₄ := sin_pos_of_pos_of_lt_pi h₂ (by linarith)
  exact pow_lt_pow_left₀ (mul_lt_mul_of_pos_left h₃ (by positivity : 0 < 2*m))
    (by positivity) (by decide)

end Toda.Folded
