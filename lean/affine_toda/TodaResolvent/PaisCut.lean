module

public import TodaResolvent.PaisKernel

/-! Split the mesh at the origin. Solve both Volterra equations and pair
their plane wave coefficients, retaining the coupling between halves. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Complex
variable {I C : Type*} [Fintype C] (κ : C → ℂ) (x : I → ℝ) (P : Matrix I C ℂ)
    (Q : Matrix C I ℂ)

theorem opposite_split (i j : I) (h : x j ≤ x i) :
    kernel κ x P Q i j = (incoming κ (-x) P * outgoing κ (-x) Q) i j := by
  rw [kernel, of_apply, Matrix.mul_apply]
  refine Finset.sum_congr rfl fun c _ => ?_
  have g : green (κ c) (x i) (x j) = green (κ c) (-x i) (-x j) := by
    rw [green, green, neg_sub_neg, abs_sub_comm]
  rw [g, split_green _ _ _ (neg_le_neg h)]
  simp only [incoming, outgoing, of_apply, Pi.neg_apply]
  ring

variable [DecidableEq I]

def west : Matrix I I ℂ := diagonal fun i => if x i < 0 then 1 else 0
def east : Matrix I I ℂ := diagonal fun i => if x i < 0 then 0 else 1

theorem halves : west x + east x = 1 := by
  ext i j
  by_cases h : i = j
  · subst j
    by_cases p : x i < 0 <;> simp [west, east, p]
  · simp [west, east, h]

variable [Fintype I]

theorem commute_cut :
    (1 + lower κ x P Q) * east x = east x * (1 + lower κ x P Q) +
      east x * (incoming κ x P * outgoing κ x Q - incoming κ (-x) P * outgoing κ (-x) Q) *
        west x := by
  ext i j
  simp only [Matrix.add_apply, east, west, mul_diagonal, diagonal_mul, Matrix.sub_apply]
  by_cases hi : x i < 0 <;> by_cases hj : x j < 0
  · simp [hi,hj]
  · have lt := hi.trans_le (not_lt.mp hj)
    simp [hi,hj,strict κ x P Q i j lt.le, ne_of_apply_ne x lt.ne]
  · have lt := hj.trans_le (not_lt.mp hi)
    simp only [hi,hj,ite_false,ite_true,one_mul,mul_one,mul_zero,Matrix.one_apply,
      ite_eq_right (ne_of_apply_ne x lt.ne.symm),lower, Matrix.sub_apply,opposite_split κ x P Q i j lt.le]
    abel
  · simp [hi,hj]

def dual : Matrix C I ℂ := outgoing κ x Q * (1 + lower κ x P Q)⁻¹

theorem dual_eq : dual κ x P Q * (1 + lower κ x P Q) = outgoing κ x Q := by
  rw [dual, Matrix.mul_assoc, nonsing_inv_mul _ (by rw [volterra_det]; exact isUnit_one),
    Matrix.mul_one]

private theorem pair_split {A F Y : Matrix I C ℂ} {B G Z : Matrix C I ℂ}
    {U L R : Matrix I I ℂ}
    (u : U*Y = A) (v : Z*U = B) (s : L+R = 1)
    (h : U*R = R*U + R*(A*B-F*G)*L) :
    B*Y = B*L*Y + Z*R*A + Z*R*(A*B-F*G)*L*Y := by
  calc
    B*Y = B*(L+R)*Y := by rw [s, Matrix.mul_one]
    _ = B*L*Y + Z*(U*R)*Y := by
      rw [← Matrix.mul_assoc Z, v, Matrix.mul_add, Matrix.add_mul]
    _ = _ := by
      rw [h, Matrix.mul_add Z, Matrix.add_mul, ← add_assoc]
      simp only [Matrix.mul_assoc,u]

variable [DecidableEq C]

def plusLeft := (1 : Matrix C C ℂ) + outgoing κ x Q * west x * solve κ x P Q
def minusLeft := -(outgoing κ (-x) Q * west x * solve κ x P Q)
def minusRight := (1 : Matrix C C ℂ) + dual κ x P Q * east x * incoming κ x P
def plusRight := -(dual κ x P Q * east x * incoming κ (-x) P)

theorem pair :
    transmission κ x P Q =
      minusRight κ x P Q * plusLeft κ x P Q - plusRight κ x P Q * minusLeft κ x P Q := by
  rw [transmission, pair_split (solve_eq κ x P Q) (dual_eq κ x P Q)
    (halves x) (commute_cut κ x P Q)]
  simp only [plusLeft,minusLeft,minusRight,plusRight,Matrix.mul_add,Matrix.add_mul,
    Matrix.mul_sub,Matrix.sub_mul,Matrix.one_mul,Matrix.mul_one,Matrix.neg_mul,
    Matrix.mul_neg,neg_neg,Matrix.mul_assoc]
  abel

end Toda.Pais
